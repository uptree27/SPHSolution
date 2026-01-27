#pragma once
#include <vector>
#include <cstddef>
#include "Physics/Particle/Particle.h"

namespace Physics::ParticleSys
{

    template<typename Real, size_t Dim>
    class particleSystem
    {
    public:
        using ParticleType = Particle<Real, Dim>;

        particleSystem() = default;

        /// 添加粒子
		size_t add_particle(const ParticleType& p); //实现在.inl文件中

        /// 获取粒子数
        size_t size() const noexcept { return particles_.size(); }

        /// 只读访问
        const ParticleType& operator[](size_t i) const;//实现在.inl文件中

        /// 可写访问
        ParticleType& operator[](size_t i);//实现在.inl文件中

        /// 清空
        void clear() { particles_.clear(); }

        /// 预分配
        void reserve(size_t n) { particles_.reserve(n); }

        /// ----------------------
        /// 列式访问接口
        /// ----------------------

        // position
        Real x(size_t i) const { return particles_[i].x(); }
        Real y(size_t i) const { return particles_[i].y(); }
        Real z(size_t i) const { return particles_[i].z(); }
        typename ParticleType::Vec& pos(size_t i) { return particles_[i].pos(); }
        const typename ParticleType::Vec& pos(size_t i) const { return particles_[i].pos(); }

        // velocity
        Real vx(size_t i) const { return particles_[i].vx(); }
        Real vy(size_t i) const { return particles_[i].vy(); }
        Real vz(size_t i) const { return particles_[i].vz(); }
		typename ParticleType::Vec& vel(size_t i) { return particles_[i].vel(); }
		const typename ParticleType::Vec& vel(size_t i) const { return particles_[i].vel(); }

        // acceleration
        // 常量版本（只读）
        const Real ax(size_t i) const { return particles_[i].ax(); }
        const Real ay(size_t i) const { return particles_[i].ay(); }
        const Real az(size_t i) const { return particles_[i].az(); }
		//非常量引用版本（可写）
        Real& ax(size_t i)  { return particles_[i].ax(); }
        Real& ay(size_t i)  { return particles_[i].ay(); }
        Real& az(size_t i)  { return particles_[i].az(); }
		typename ParticleType::Vec& acc(size_t i) { return particles_[i].acc(); }
		const typename ParticleType::Vec& acc(size_t i) const { return particles_[i].acc(); }

        // mass
        Real mass(size_t i) const { return particles_[i].mass(); }

        // smoothing length
        Real h(size_t i) const { return particles_[i].h(); }

        // density
        Real& rho(size_t i) { return particles_[i].rho(); }
        const Real& rho(size_t i) const { return particles_[i].rho(); }

        // pressure
        Real& p(size_t i) { return particles_[i].p(); }
        const Real& p(size_t i) const { return particles_[i].p(); }

    private:
        std::vector<ParticleType> particles_;
    };
} // namespace Physics::ParticleSys
#include "particleSystem.inl"