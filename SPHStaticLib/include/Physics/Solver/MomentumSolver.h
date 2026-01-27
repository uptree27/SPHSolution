#pragma once
#include "Physics/ParticleSys/ParticleSystem.h"

namespace Physics::Solver
{

    /**
     * @brief Generic momentum solver for SPH
     *
     * Computes particle accelerations due to pressure, viscosity, gravity...
     */
    template<typename T, size_t Dim>
    class MomentumSolver
    {
    public:
        virtual ~MomentumSolver() = default;

        virtual void initialize(ParticleSys::particleSystem<T, Dim>& system) {}

        /// Compute acceleration or RHS term (force = m * a)
        virtual void computeMomentum(ParticleSys::particleSystem<T, Dim>& system) = 0;
    };

} // namespace SPHPhysics::Solver

