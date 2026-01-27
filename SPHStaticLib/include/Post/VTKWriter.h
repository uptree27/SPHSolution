#pragma once

#include <fstream>
#include <string>
#include "Physics/ParticleSys/particleSystem.h"

namespace Physics::Post
{
    template<typename T, size_t Dim>
    class VTKWriter
    {
    public:
        VTKWriter(const std::string& folder) : _folder(folder) {}

        void write(const ParticleSys::particleSystem<T, Dim>& system, size_t step);

    private:
        std::string _folder;
    };
}
#include "VTKWriter.inl"
