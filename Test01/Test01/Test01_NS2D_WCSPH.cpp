#include <iostream>
#include <memory>
#include <cmath>

#include "Physics/ParticleSys/particleSystem.h"
#include "Physics/Particle/Particle.h"
#include "Physics/ControlModel/NS_WCSPH.h"
#include "Physics/Solver/WCSPH/WCSPH_Density.h"
#include "Physics/Solver/WCSPH/WCSPH_Momentum.h"
#include "Physics/Solver/WCSPH/WCSPH_TimeIntegrator.h"
#include "Physics/Boundary/BoundaryCondition.h"
#include "Post/VTKWriter.h"

using namespace Physics;
using namespace Post;

int main()
{
    constexpr size_t Dim = 2;
    using Real = double;

    ParticleSys::particleSystem<Real, Dim> system;

    const size_t nx = 10;
    const size_t ny = 10;
    Real spacing = 0.01;
	Real mass = 0.1;    //解析密度=mass/spacing^Dim
    Real h = spacing * 1.3;

    // Create particles
    for (size_t i = 0; i < nx; ++i)
        for (size_t j = 0; j < ny; ++j)
        {
            std::array<Real, Dim> pos{ i * spacing, j * spacing };
            ParticleSys::Particle<Real, Dim> p(pos, mass);
            p.set_h(h);
            system.add_particle(p);
        }

    auto densitySolver = std::make_shared<Solver::WCSPH::WCSPH_Density<Real, Dim>>();
    auto momentumSolver = std::make_shared<Solver::WCSPH::WCSPH_Momentum<Real, Dim>>();
    auto timeIntegrator = std::make_shared<Solver::WCSPH::WCSPH_TimeIntegrator<Real, Dim>>();

    // Add gravity (optional)
    momentumSolver->setGravity({ 0.0, -9.81 });

    ControlModel::NS_WCSPH<Real, Dim> solver(densitySolver, momentumSolver, timeIntegrator);

    // Boundary
    auto fixedBoundary = std::make_shared<Boundary::FixedBoundary<Real, Dim>>();
    fixedBoundary->setBounds({ 0.0, 0.0 }, { nx * spacing, ny * spacing });

    solver.initialize(system);

    VTKWriter<Real, Dim> vtk("output");

    Real dt = 0.001;
    size_t stepCount = 100;

	Real rho0 = 1000.0;  // 目标密度，水的密度约为1000 kg/m^3

    for (size_t step = 0; step < stepCount; ++step)
    {
        fixedBoundary->apply(system, dt);
        solver.step(system, dt);


        // Print diagnostics

        Real rho_err_sum = 0;
        Real accel_err_sum = 0;

        for (size_t i = 0; i < system.size(); ++i)
        {
			Real rho_num = system.rho(i);//对象是非const的，只能调用非const方法
			//通过下面这种方法可以强制转换为const对象，从而调用const方法
            /*const Real rho = static_cast<const ParticleSys::particleSystem<Real, Dim>&>(system).rho(i);*/
            Real ax_num = system.ax(i);
            Real ay_num = system.ay(i);

            // analytical expectations:
            Real rho_exact = rho0;
            Real ax_exact = 0.0;
            Real ay_exact = -9.81;

            rho_err_sum += std::abs(rho_num - rho_exact);
            accel_err_sum += std::abs(ax_num - ax_exact) + std::abs(ay_num - ay_exact);

            std::cout << "Particle " << i
                << "  rho=" << rho_num
                << "  ax=" << ax_num
                << "  ay=" << ay_num
                << std::endl;
        }

        std::cout << "Step " << step
            << " avg rho error = " << rho_err_sum / system.size()
            << " avg accel error = " << accel_err_sum / system.size()
            << std::endl;
		if (step % 10 == 0)//每10步输出数据
        vtk.write(system, step);
    }

    return 0;
}
