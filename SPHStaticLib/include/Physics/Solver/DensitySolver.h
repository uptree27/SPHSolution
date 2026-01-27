#pragma once
#include "Physics/ParticleSys/particleSystem.h"

namespace Physics::Solver
{

    /**
     * @brief Generic density solver for SPH
     *
     * Supports summation-density SPH / continuity-SPH
     * T = float or double
     * Dim = 1,2,3
     */
    template<typename T, size_t Dim>
    class DensitySolver
    {
    public:
        virtual ~DensitySolver() = default;

        /// Optional init step
        virtual void initialize(ParticleSys::particleSystem<T, Dim>& system) {}

        /// Perform density evaluation
        virtual void computeDensity(ParticleSys::particleSystem<T, Dim>& system) = 0;
    };

} // namespace SPHPhysics::Solver
