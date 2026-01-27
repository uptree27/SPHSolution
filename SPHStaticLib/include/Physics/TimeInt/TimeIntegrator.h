#pragma once
#include "Physics/ParticleSys/particleSystem.h"

namespace Physics::TimeInt
{

    /**
     * @brief Generic time integrator for SPH particle systems
     *
     * examples: explicit Euler, Verlet, symplectic, RK2, RK4...
     */
    template<typename T, size_t Dim>
    class TimeIntegrator
    {
    public:
        virtual ~TimeIntegrator() = default;

        virtual void initialize(ParticleSys::particleSystem<T, Dim>& system) {}
        virtual bool needKDK() const = 0;
		virtual bool needInitialAcceleration() const = 0;
        /// perform one time step update of particles
		virtual void integrate_singlestep(ParticleSys::particleSystem<T, Dim>& system, T dt) = 0;
        virtual void integrate_kick1(ParticleSys::particleSystem<T, Dim>& system, T dt) = 0;
        virtual void integrate_kick2(ParticleSys::particleSystem<T, Dim>& system, T dt) = 0;
    };

} // namespace SPHPhysics::TimeInt#pragma once
