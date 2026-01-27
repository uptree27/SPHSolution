#include "Physics/ControlModel/NS_WCSPH.h"

namespace Physics::ControlModel
{
    template<typename T, size_t Dim>
    NS_WCSPH<T, Dim>::NS_WCSPH(
        std::shared_ptr<Solver::DensitySolver<T, Dim>> densitySolver,
        std::shared_ptr<Solver::MomentumSolver<T, Dim>> momentumSolver,
        std::shared_ptr<TimeInt::TimeIntegrator<T, Dim>> timeIntegrator
    ) :
        m_densitySolver(std::move(densitySolver)),
        m_momentumSolver(std::move(momentumSolver)),
        m_timeIntegrator(std::move(timeIntegrator))
    {
    }


    template<typename T, size_t Dim>
    void NS_WCSPH<T, Dim>::initialize(ParticleSys::particleSystem<T, Dim>& system)
    {
        if (m_densitySolver)
            m_densitySolver->initialize(system);

        if (m_momentumSolver)
            m_momentumSolver->initialize(system);

        if (m_timeIntegrator)
            m_timeIntegrator->initialize(system);
    }


    //corrected implementation using size_t instead of int
    template<typename T, size_t Dim>
    void NS_WCSPH<T, Dim>::step(ParticleSys::particleSystem<T, Dim>& system, T dt)
    {
        if (m_timeIntegrator->needInitialAcceleration()) 
           {
               m_densitySolver->computeDensity(system);
               m_momentumSolver->computeMomentum(system);
           }       
        if (m_timeIntegrator->needKDK())
          {
          // 1. Integrate velocity_half, position,kick1
          if (m_timeIntegrator)
              m_timeIntegrator->integrate_kick1(system, dt);
          // 2. Compute density field
          if (m_densitySolver)
              m_densitySolver->computeDensity(system);
          // 3. Compute acceleration / momentum RHS
          if (m_momentumSolver)
              m_momentumSolver->computeMomentum(system);
		  // 4. Integrate velocity,kick2
          if (m_timeIntegrator)
            m_timeIntegrator->integrate_kick2(system, dt);
       }else{
          // Single-step integrator
          if (m_densitySolver)
              m_densitySolver->computeDensity(system);
          if (m_momentumSolver)
              m_momentumSolver->computeMomentum(system);
          if (m_timeIntegrator)
			  m_timeIntegrator->integrate_singlestep(system, dt);
	   }
    }

    // Explicit template instantiation
    template class NS_WCSPH<float, 1>;
    template class NS_WCSPH<float, 2>;
    template class NS_WCSPH<float, 3>;
    template class NS_WCSPH<double, 1>;
    template class NS_WCSPH<double, 2>;
    template class NS_WCSPH<double, 3>;

} // namespace Physics::ControlModel
