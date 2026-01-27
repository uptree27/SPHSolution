#pragma once
#include <cmath>
#include <cstddef>
#include "../../ParticleSys/particleSystem.h"
#include "../../../SPHMath/Kernel/LucyQuarticKernelEvalFunc.h"

namespace Physics::Solver::WCSPH
{
    template<typename T, size_t Dim>
    class WCSPH_Momentum : public Physics::Solver::MomentumSolver<T, Dim>
    {
    private:
		std::array<T, Dim> gravity_{}; // 默认初始化为0，只有调用setGravity后才有值
    public:
        void setGravity(const std::array<T, Dim>& g)
        {
            gravity_ = g;
        }

        void computeMomentum(ParticleSys::particleSystem<T, Dim>& particles) override
        {
            const size_t N = particles.size();
            const T mu = 0.01;

            // Step 1: 预分配应力张量
            std::vector<T> sigma_xx(N);

            std::vector<T> sigma_xy, sigma_yy;
            std::vector<T> sigma_xz, sigma_yz, sigma_zz;

            if constexpr (Dim >= 2) {
                sigma_xy.resize(N);
                sigma_yy.resize(N);
            }
            if constexpr (Dim == 3) {
                sigma_xz.resize(N);
                sigma_yz.resize(N);
                sigma_zz.resize(N);
            }

            // Step 2: 第一遍，求 σ
            for (size_t i = 0; i < N; ++i)
            {
                T dvxdx = 0, dvxdy = 0, dvxdz = 0;
                T dvydx = 0, dvydy = 0, dvydz = 0;
                T dvzdx = 0, dvzdy = 0, dvzdz = 0; 
                for (size_t j = 0; j < N; ++j)
                {
                    if (i == j) continue;

                    auto kernelRes = SPHMath::Kernel::LucyQuarticKernelEval(
                        particles.x(i), particles.y(i), particles.z(i),
                        particles.x(j), particles.y(j), particles.z(j),
                        particles.h(i));

                    T dx = particles.x(i) - particles.x(j);
                    T dy = particles.y(i) - particles.y(j);
                    T dz = particles.z(i) - particles.z(j);

                    T mj = particles.mass(j);
                    T rhoj = particles.rho(j);

                    // -------- ∇v 贡献 ----------
                    dvxdx += mj / rhoj * particles.vx(j) * kernelRes.lambdaxhh * dx;

                    if constexpr (Dim >= 2) {
                        dvxdy += mj / rhoj * particles.vx(j) * kernelRes.lambdaxhh * dy;
                        dvydx += mj / rhoj * particles.vy(j) * kernelRes.lambdaxhh * dx;
                        dvydy += mj / rhoj * particles.vy(j) * kernelRes.lambdaxhh * dy;
                    }

                    if constexpr (Dim == 3) {
                        dvxdz += mj / rhoj * particles.vx(j) * kernelRes.lambdaxhh * dz;
                        dvzdx += mj / rhoj * particles.vz(j) * kernelRes.lambdaxhh * dx;
                        dvydz += mj / rhoj * particles.vy(j) * kernelRes.lambdaxhh * dz;
                        dvzdy += mj / rhoj * particles.vz(j) * kernelRes.lambdaxhh * dy;
                        dvzdz += mj / rhoj * particles.vz(j) * kernelRes.lambdaxhh * dz;
                    }
                }

                // ---------- 构建 σ(i) ----------

                T div_v = dvxdx;
                if constexpr (Dim >= 2) div_v += dvydy;
                if constexpr (Dim == 3) div_v += dvzdz;

                sigma_xx[i] = -particles.p(i) - 2.0 / 3.0 * mu * div_v + 2.0 * mu * dvxdx;

                if constexpr (Dim >= 2) {
                    sigma_yy[i] = -particles.p(i) - 2.0 / 3.0 * mu * div_v + 2.0 * mu * dvydy;
                    sigma_xy[i] = mu * (dvxdy + dvydx);
                }

                if constexpr (Dim == 3) {
                    sigma_zz[i] = -particles.p(i) - 2.0 / 3.0 * mu * div_v + 2.0 * mu * dvzdz;
                    sigma_xz[i] = mu * (dvxdz + dvzdx);
                    sigma_yz[i] = mu * (dvydz + dvzdy);
                }
            }

            // Step 3: 第二遍，计算应力散度
            for (size_t i = 0; i < N; ++i)
            {
                T ax = 0, ay = 0, az = 0;

                for (size_t j = 0; j < N; ++j)
                {
                    if (i == j) continue;

                    auto kernelRes = SPHMath::Kernel::LucyQuarticKernelEval(
                        particles.x(i), particles.y(i), particles.z(i),
                        particles.x(j), particles.y(j), particles.z(j),
						particles.h(i));//这里如果是一维、二维粒子，多余的是0，不影响计算

                    T dx = particles.x(i) - particles.x(j);
                    T dy = particles.y(i) - particles.y(j);
                    T dz = particles.z(i) - particles.z(j);

                    T mj = particles.mass(j);
                    T rhoj = particles.rho(j);

                    T dWx = kernelRes.lambdaxhh * dx;
                    T dWy = kernelRes.lambdaxhh * dy;
                    T dWz = kernelRes.lambdaxhh * dz;

                    ax += mj / rhoj * sigma_xx[j] * dWx;

                    if constexpr (Dim >= 2) {
                        ax += mj / rhoj * sigma_xy[j] * dWy;
                        ay += mj / rhoj * sigma_xy[j] * dWx
                            + mj / rhoj * sigma_yy[j] * dWy;
                    }

                    if constexpr (Dim == 3) {
                        ax += mj / rhoj * sigma_xz[j] * dWz;
                        ay += mj / rhoj * sigma_yz[j] * dWz;
                        az += mj / rhoj * (sigma_xz[j] * dWx
                            + sigma_yz[j] * dWy
                            + sigma_zz[j] * dWz);
                    }
                }
				// 这里的particles是非const对象，
				// 这里如果是Real ax(size_t i) const { return particles_[i].ax(); },会报错，因为ax()是const方法，只读，且是返回值
				// 调用的是particleSystem.h中的Real& ax(size_t i)  { return particles_[i].ax(); }
				// 注意上面是非const引用，可以直接修改原数据
				particles.ax(i) = ax / particles.rho(i)+ gravity_[0];
                if constexpr (Dim >= 2) particles.ay(i) = ay / particles.rho(i)+ gravity_[1];
				if constexpr (Dim == 3) particles.az(i) = az / particles.rho(i)+ gravity_[2];

				//下面是另一种写法，效果一样
                //auto& acc = particles.acc(i);
                //acc[0] = ax / particles.rho(i);
                //if constexpr (Dim >= 2) acc[1] = ay / particles.rho(i);
				//if constexpr (Dim == 3) acc[2] = az / particles.rho(i) - 9.8;
            }       

        }
    };
}
