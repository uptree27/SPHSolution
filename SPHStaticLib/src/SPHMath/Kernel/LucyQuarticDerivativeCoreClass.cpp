#include "SPHMath/Kernel/LucyQuarticDerivativeCoreClass.h"
#include <cmath>
#include <type_traits>

namespace SPHMath::Kernel
{
    // normalized distance version
    template<typename T>
    T LucyQuarticDerivativeCore<T>::DerivativeCore_R(T R)
    {
        if (R >= static_cast<T>(1))
            return static_cast<T>(0);

        return static_cast<T>(12) * (static_cast<T>(-1) + static_cast<T>(2) * R - R * R);
    }

    // r, h version
    template<typename T>
    T LucyQuarticDerivativeCore<T>::DerivativeCore_r_h(T r, T h)
    {
        if (r >= h)
            return static_cast<T>(0);

        T R = r / h;
        return DerivativeCore_R(R) / (h * h);
    }

    // ----------------- 1D version ------------------
    template<typename T>
    T LucyQuarticDerivativeCore<T>::DerivativeCore(T x1, T x2, T h)
    {
        T r = std::fabs(x1 - x2);

        // SPH error checking hook
        // SphMathClass::r_h_Exception(r, h);

        T alpha = static_cast<T>(5) / (static_cast<T>(4) * h);
        return alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_r_h(r, h);
    }

    // ----------------- 2D version ------------------
    template<typename T>
    T LucyQuarticDerivativeCore<T>::DerivativeCore(
        T x1, T y1,
        T x2, T y2,
        T h)
    {
        T dx = x1 - x2;
        T dy = y1 - y2;
        T r = std::sqrt(dx * dx + dy * dy);

        // SPH error checking hook
        // SphMathClass::r_h_Exception(r, h);

        if constexpr (std::is_same_v<T, float>) {
            constexpr T pi = static_cast<T>(3.14159265358979323846f);
            T alpha = static_cast<T>(5) / (pi * h * h);
            return alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_r_h(r, h);
        }
        else {
            // 对于 double 类型，使用 std::numbers::pi
            // 注意：需要 C++20
            constexpr T pi = static_cast<T>(3.14159265358979323846);
            // 如果支持 C++20，可以用：
            // using namespace std::numbers;
            // constexpr T pi = pi_v<T>;
            T alpha = static_cast<T>(5) / (pi * h * h);
            return alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_r_h(r, h);
        }
    }

    // ----------------- 3D version ------------------
    template<typename T>
    T LucyQuarticDerivativeCore<T>::DerivativeCore(
        T x1, T y1, T z1,
        T x2, T y2, T z2,
        T h)
    {
        T dx = x1 - x2;
        T dy = y1 - y2;
        T dz = z1 - z2;
        T r = std::sqrt(dx * dx + dy * dy + dz * dz);

        // SPH error checking hook
        // SphMathClass::r_h_Exception(r, h);

        if constexpr (std::is_same_v<T, float>) {
            constexpr T pi = static_cast<T>(3.14159265358979323846f);
            T alpha = static_cast<T>(105) / (static_cast<T>(16) * pi * h * h * h);
            return alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_r_h(r, h);
        }
        else {
            constexpr T pi = static_cast<T>(3.14159265358979323846);
            T alpha = static_cast<T>(105) / (static_cast<T>(16) * pi * h * h * h);
            return alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_r_h(r, h);
        }
    }

    // 显式实例化
    template class LucyQuarticDerivativeCore<float>;
    template class LucyQuarticDerivativeCore<double>;

} // namespace SPHMath::Kernel