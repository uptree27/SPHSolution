#pragma once
#include <cassert>
namespace Physics::ParticleSys
{
    template<typename Real, size_t Dim>
    size_t particleSystem<Real, Dim>::add_particle(const ParticleType& p)
    {
        particles_.push_back(p);
        return particles_.size() - 1;
    }

    template<typename Real, size_t Dim>
    const typename particleSystem<Real, Dim>::ParticleType&
        particleSystem<Real, Dim>::operator[](size_t i) const
    {
        assert(i < particles_.size());
        return particles_[i];
    }

    template<typename Real, size_t Dim>
    typename particleSystem<Real, Dim>::ParticleType&
        particleSystem<Real, Dim>::operator[](size_t i)
    {
        assert(i < particles_.size());
        return particles_[i];
    }

} // namespace Physics::ParticleSys

