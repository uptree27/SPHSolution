#include "Physics/TimeInt/TimeIntegrator.h"

namespace Physics::TimeInt
{
    template class TimeIntegrator<float, 1>;
    template class TimeIntegrator<float, 2>;
    template class TimeIntegrator<float, 3>;
    template class TimeIntegrator<double, 1>;
    template class TimeIntegrator<double, 2>;
    template class TimeIntegrator<double, 3>;
}
