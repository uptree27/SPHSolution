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

    //建立 2D dam break 初始水块
    Real spacing = 0.01;
    Real h = spacing * 1.3;
    Real mass = 0.1;

    Real tank_W = 0.5;      // 水槽宽度
    Real tank_H = 0.5;      // 水槽高度
    Real dam_W = 0.25;     // 水块宽度
    Real dam_H = 0.25;     // 水块高度

    for (Real x = 0; x <= dam_W; x += spacing)
    {
        for (Real y = 0; y <= dam_H; y += spacing)
        {
            std::array<Real, Dim> pos{ x, y };
			ParticleSys::Particle<Real, Dim> p(pos, mass);//Particle构造，传入位置和质量，这两个没有默认值，必须传入
            p.set_h(h);
            system.add_particle(p);
        }
    }

    std::cout << "Initial particles: " << system.size() << std::endl;

    //创建 SPH 求解器模块
	//这里使用智能指针来管理内存
	//后面有别的方法，如DFSPH,PCISPH等，可以替换相应的求解器模块
    auto densitySolver = std::make_shared<Solver::WCSPH::WCSPH_Density<Real, Dim>>();
    auto momentumSolver = std::make_shared<Solver::WCSPH::WCSPH_Momentum<Real, Dim>>();
    auto timeIntegrator = std::make_shared<Solver::WCSPH::WCSPH_TimeIntegrator<Real, Dim>>();

    //添加重力加速度
    momentumSolver->setGravity({ 0.0, -9.81 });
	//设置时间积分方案为 Velocity Verlet
	timeIntegrator->setScheme(Solver::WCSPH::WCSPH_TimeIntegrator<Real, Dim>::Scheme::VelocityVerlet);

	//这里发生了派生类指针赋值给基类指针的隐式转换
    ControlModel::NS_WCSPH<Real, Dim> solver(densitySolver, momentumSolver, timeIntegrator);

    // 创建边界（长方形水槽）
    auto wallBoundary = std::make_shared<Boundary::FixedBoundary<Real, Dim>>();

    std::array<Real, Dim> min_bound{ 0.0, 0.0 };
    std::array<Real, Dim> max_bound{ tank_W, tank_H };
    wallBoundary->setBounds(min_bound, max_bound);

    //初始化求解器
    solver.initialize(system);

    //时间步推进
    VTKWriter<Real, Dim> vtk("dam_output");

    Real dt = 0.0002;
    size_t nStep = 2000;

    for (size_t step = 0; step < nStep; ++step)
    {
        wallBoundary->apply(system, dt);
        solver.step(system, dt);

        if (step % 100 == 0)   // 每 50 步输出一次
        {
            vtk.write(system, step);
            std::cout << "Step: " << step << std::endl;
        }
    }

    return 0;
    // 修改推送测试2
}
