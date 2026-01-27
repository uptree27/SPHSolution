#pragma once
#include "../DensitySolver.h"
#include "../../ParticleSys/particleSystem.h"
#include "../../../SPHMath/Kernel/LucyQuarticKernelClass.h"
#include <vector>
#include <cmath>

namespace Physics::Solver::WCSPH
{

    template<typename T, size_t Dim>
    class WCSPH_Density : public Physics::Solver::DensitySolver<T, Dim>
    {
    public:
        void computeDensity(ParticleSys::particleSystem<T,Dim>& particles) override
        {
            const size_t N = particles.size();
            //遍历全部粒子（暴力 O(N²)）：正确，但慢
            //邻域搜索（Grid / Hashing / KDTree）：正确且快
			//现在正式遍历全部粒子，在kernel及其导数计算时，限制距离 r < h，r >= h 时，W 和 dW 都为 0
            for (size_t i = 0; i < N; ++i)
            {
                T rho_i = 0;
                T W;
                for (size_t j = 0; j < N; ++j)
                {

                    if constexpr (Dim == 1)
                    {
                        W = SPHMath::Kernel::LucyQuarticKernel<T>::W(
                            particles.x(i), particles.x(j), particles.h(i));
                    }
                    else if constexpr (Dim == 2)
                    {
                        W = SPHMath::Kernel::LucyQuarticKernel<T>::W(
                            particles.x(i), particles.y(i),
                            particles.x(j), particles.y(j),
                            particles.h(i));
                    }
                    else if constexpr (Dim == 3)
                    {
                        W = SPHMath::Kernel::LucyQuarticKernel<T>::W(
                            particles.x(i), particles.y(i), particles.z(i),
                            particles.x(j), particles.y(j), particles.z(j),
                            particles.h(i));
                    }
                rho_i += particles.mass(j) * W;
                }

                particles.rho(i) = rho_i;
				// 由状态方程计算压力 p_i
                const T c0 = T(20.0);      // 人工声速（示例），须根据 spacing/spacing*h 调整
                const T rho0 = T(1000.0);  // 参考密度（或用 mass/vol 计算）

                //pi​=B[(ρ0/​ρi​​)^gamma−1],B=c0*c0*ρ0/​gamma
				particles.p(i) = (c0 * c0 * rho0 / 7.0 )* (std::pow(rho_i / rho0, 7.0) - 1.0); 
            }
        }
    };

} // namespace SPHPhysic::Solver::WCSPH
