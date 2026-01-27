#include "Physics/Boundary/BoundaryCondition.h"

namespace Physics::Boundary
{

	template class BoundaryCondition<float, 1>;
	template class BoundaryCondition<float, 2>;
	template class BoundaryCondition<float, 3>;

	template class BoundaryCondition<double, 1>;
	template class BoundaryCondition<double, 2>;
	template class BoundaryCondition<double, 3>;

	template class FixedBoundary<float, 1>;
	template class FixedBoundary<float, 2>;
	template class FixedBoundary<float, 3>;

	template class FixedBoundary<double, 1>;
	template class FixedBoundary<double, 2>;
	template class FixedBoundary<double, 3>;

} // namespace Physics::Boundary
