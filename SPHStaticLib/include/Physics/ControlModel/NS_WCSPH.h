#pragma once
#include <memory>
#include "Physics/Solver/DensitySolver.h"
#include "Physics/Solver/MomentumSolver.h"
#include "Physics/TimeInt/TimeIntegrator.h"
#include "Physics/ParticleSys/particleSystem.h"  // 注意这里的路径

namespace Physics::ControlModel
{
    template<typename T, size_t Dim>
    class NS_WCSPH
    {
    public:
        NS_WCSPH(
            std::shared_ptr<Solver::DensitySolver<T, Dim>> densitySolver,
            std::shared_ptr<Solver::MomentumSolver<T, Dim>> momentumSolver,
            std::shared_ptr<TimeInt::TimeIntegrator<T, Dim>> timeIntegrator
        );

        void initialize(ParticleSys::particleSystem<T, Dim>& system);  

        void step(ParticleSys::particleSystem<T, Dim>& system, T dt);  

    private:
        std::shared_ptr<Solver::DensitySolver<T, Dim>>   m_densitySolver;
        std::shared_ptr<Solver::MomentumSolver<T, Dim>>  m_momentumSolver;
        std::shared_ptr<TimeInt::TimeIntegrator<T, Dim>> m_timeIntegrator;
    };
}