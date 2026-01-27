#include "Physics/Solver/DensitySolver.h"

namespace Physics::Solver
{
    template class DensitySolver<float, 1>;
    template class DensitySolver<float, 2>;
    template class DensitySolver<float, 3>;
    template class DensitySolver<double, 1>;
    template class DensitySolver<double, 2>;
    template class DensitySolver<double, 3>;
}
