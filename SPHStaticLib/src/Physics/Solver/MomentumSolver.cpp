#include "Physics/Solver/MomentumSolver.h"

namespace Physics::Solver
{
    template class MomentumSolver<float, 1>;
    template class MomentumSolver<float, 2>;
    template class MomentumSolver<float, 3>;
    template class MomentumSolver<double, 1>;
    template class MomentumSolver<double, 2>;
    template class MomentumSolver<double, 3>;
}
