#pragma once
#include <vector>
#include <memory>
#include "Physics/ParticleSys/particleSystem.h"

namespace Physics::Boundary
{

    /**
     * @brief 基础边界条件接口类
     * T = float / double
     * Dim = 1,2,3
     */
    template<typename T, size_t Dim>
    class BoundaryCondition
    {
    public:
        virtual ~BoundaryCondition() = default;

        /**
         * @brief 初始化边界条件
         *        可在此创建虚拟粒子或记录边界数据
         */
        virtual void initialize(ParticleSys::particleSystem<T, Dim>& system) {}

        /**
         * @brief 对粒子系统施加边界条件
         *        例如：反弹、固定、周期、力约束等
         * @param dt 时间步
         */
        virtual void apply(ParticleSys::particleSystem<T, Dim>& system, T dt) = 0;
    };


    /**
     * @brief 简单固定边界（wall / fixed）
     *        将粒子位置限制在 min/max 范围内
     */
    template<typename T, size_t Dim>
    class FixedBoundary : public BoundaryCondition<T, Dim>
    {
    public:
        FixedBoundary() = default;

        // 设置边界最小值和最大值
        void setBounds(const std::array<T, Dim>& min, const std::array<T, Dim>& max)
        {
            min_bound = min;
            max_bound = max;
        }

        void apply(ParticleSys::particleSystem<T, Dim>& system, T dt) override
        {
            const size_t N = system.size();
            for (size_t i = 0; i < N; ++i)
            {
                // 检查每个维度
                for (size_t d = 0; d < Dim; ++d)
                {
                    T pos = system[i].pos()[d];
                    T vel = system[i].vel()[d];
                    if (pos < min_bound[d])
                    {
                        system[i].pos()[d] = min_bound[d];
                        system[i].vel()[d] *= -0.3; //
                    }
                    else if (pos > max_bound[d])
                    {
                        system[i].pos()[d] = max_bound[d];
                        system[i].vel()[d] *= -0.3;
                    }
                }
            }
        }

    private:
        std::array<T, Dim> min_bound{};
        std::array<T, Dim> max_bound{};
    };

} // namespace Physics::Boundary

