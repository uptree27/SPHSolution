#pragma once

#include "../../ParticleSys/particleSystem.h"
#include "../../TimeInt/TimeIntegrator.h"

namespace Physics::Solver::WCSPH
{
    template<typename T, size_t Dim>
    class WCSPH_TimeIntegrator : public Physics::TimeInt::TimeIntegrator<T, Dim>
    {
    public:

        enum class Scheme
        {
            ExplicitEuler,
            VelocityVerlet
        };

        WCSPH_TimeIntegrator(Scheme scheme = Scheme::VelocityVerlet)
            : _scheme(scheme)
        {
        }

        /// allow changing scheme at runtime
        void setScheme(Scheme scheme)
        {
            _scheme = scheme;
        }

		/// check if half-step velocity buffer is needed
        bool needKDK() const override
        {
            return _scheme == Scheme::VelocityVerlet;
		}

        bool needInitialAcceleration() const override
        {
            return _firstStep && (_scheme == Scheme::VelocityVerlet);
        }

        /// initialize buffers (called once before simulation starts)
        void initialize(ParticleSys::particleSystem<T, Dim>& system) override
        {
            _firstStep = true;  // 初始化时标记为 true
            _lastN = system.size();

            if (_scheme == Scheme::VelocityVerlet)
            {
                _v_half.assign(_lastN, std::array<T, Dim>{});
            }
        }

        /// update step (runtime dt is passed by solver)
        void integrate_singlestep(ParticleSys::particleSystem<T, Dim>& system, T dt) override
        {
            // 断言检查
            assert(_scheme == Scheme::ExplicitEuler &&
                "integrateSingleStep should only be called for ExplicitEuler scheme");
           explicitEuler(system, dt);
        }
        
        
        void integrate_kick1(ParticleSys::particleSystem<T, Dim>& system, T dt) override
        {
            assert(_scheme == Scheme::VelocityVerlet &&
                "integrateKDK_Step1 should only be called for VelocityVerlet scheme");
            velocityVerlet_kick1(system, dt);
            _firstStep = false;
        }
        void integrate_kick2(ParticleSys::particleSystem<T, Dim>& system, T dt) override
        {
            assert(_scheme == Scheme::VelocityVerlet &&
                "integrateKDK_Step2 should only be called for VelocityVerlet scheme");
            velocityVerlet_kick2(system, dt);
            _firstStep = false;
        }

    private:
        bool _firstStep = true;

        Scheme _scheme;

        /// buffer for Velocity Verlet half-step velocity
        std::vector<std::array<T, Dim>> _v_half;

        /// record last system size to resize buffers when scheme changes
        size_t _lastN = 0;

        /// explicit Euler:  x += v dt, v += a dt
        void explicitEuler(ParticleSys::particleSystem<T, Dim>& system, T dt)
        {
            const size_t N = system.size();
            for (size_t i = 0; i < N; ++i)
            {
                auto& pos = system.pos(i);
                auto& vel = system.vel(i);
                auto& acc = system.acc(i);

                for (size_t d = 0; d < Dim; ++d)
                {
					//标准的显式欧拉，就是先更新位置，再更新速度
					//也就是说位置用的是上一步的速度
                    //速度用的是上一步的加速度
                    pos[d] += vel[d] * dt;
                    vel[d] += acc[d] * dt;
                }
            }
        }

        /**
         * Velocity Verlet:
         *   v_half = v + 0.5*a*dt
         *   x     += v_half*dt
         *   (density + force recalculated by solver)
         *   v     = v_half + 0.5*a_new*dt
         */
        void velocityVerlet_kick1(ParticleSys::particleSystem<T, Dim>& system, T dt)
        {
            const size_t N = system.size();
            // --- predictor ---
            for (size_t i = 0; i < N; ++i)
            {
                auto& pos = system.pos(i);
                auto& vel = system.vel(i);
                auto& acc = system.acc(i);

                for (size_t d = 0; d < Dim; ++d)
                {
                    _v_half[i][d] = vel[d] + static_cast<T>(0.5) * acc[d] * dt;
                    pos[d] += _v_half[i][d] * dt;
                }
            }
        }

		// kick1 and kick2 are separated to allow force recalculation in between
		//compute velocity_half based on old acceleration, then compute position
        //kick1
		//compute new velocity based on new acceleration
		//kick2
        void velocityVerlet_kick2(ParticleSys::particleSystem<T, Dim>& system, T dt)
        {
            const size_t N = system.size();
            // --- corrector ---
            for (size_t i = 0; i < N; ++i)
            {
                auto& vel = system.vel(i);
                auto& acc = system.acc(i);

                for (size_t d = 0; d < Dim; ++d)
                {
                    vel[d] = _v_half[i][d] + static_cast<T>(0.5) * acc[d] * dt;
                }
            }
        }
    };
}
