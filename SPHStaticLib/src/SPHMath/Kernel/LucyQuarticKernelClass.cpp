#include "SPHMath/Kernel/LucyQuarticKernelClass.h"
#include <numbers>
#include <type_traits>

namespace SPHMath::Kernel
{
	// 静态断言确保只使用浮点类型，包括 float 和 double 和 long double
    template<typename T>
    void LucyQuarticKernel<T>::check_r_h(T r, T h)
    {
        static_assert(std::is_floating_point_v<T>,
            "LucyQuarticKernel only supports floating point types");

        if (h <= static_cast<T>(0))
            throw std::runtime_error("Kernel width h must be > 0.");
        if (r < static_cast<T>(0))
            throw std::runtime_error("Distance r cannot be negative.");
    }

    // 核函数 R 版本 (归一化距离)
    template<typename T>
    T LucyQuarticKernel<T>::kernel_R(T R)
    {
        if (R > static_cast<T>(1))
            return static_cast<T>(0);

        return static_cast<T>(1) - (static_cast<T>(6) - static_cast<T>(8) * R +
            static_cast<T>(3) * R * R) * R * R;
    }

    // 内部核函数 r,h 版本
    template<typename T>
    T LucyQuarticKernel<T>::kernel_r_h(T r, T h)
    {
        if (r > h)
            return static_cast<T>(0);

        T R = r / h;
        return kernel_R(R);  // 调用 R 版本
    }

    // 1D 核函数
    template<typename T>
    T LucyQuarticKernel<T>::W(T x1, T x2, T h)
    {
        T r = std::abs(x1 - x2);
        check_r_h(r, h);

        T alpha = static_cast<T>(5) / (static_cast<T>(4) * h);
        return alpha * kernel_r_h(r, h);
    }

    // 2D 核函数
    template<typename T>
    T LucyQuarticKernel<T>::W(T x1, T y1,
        T x2, T y2,
        T h)
    {
        T dx = x1 - x2;
        T dy = y1 - y2;
        T r = std::sqrt(dx * dx + dy * dy);

        check_r_h(r, h);

        if constexpr (std::is_same_v<T, float>) {
            constexpr T pi = static_cast<T>(3.14159265358979323846f);
            T alpha = static_cast<T>(5) / (pi * h * h);
            return alpha * kernel_r_h(r, h);
        }
        else {
            constexpr T pi = static_cast<T>(std::numbers::pi);
            T alpha = static_cast<T>(5) / (pi * h * h);
            return alpha * kernel_r_h(r, h);
        }
    }

    // 3D 核函数
    template<typename T>
    T LucyQuarticKernel<T>::W(T x1, T y1, T z1,
        T x2, T y2, T z2,
        T h)
    {
        T dx = x1 - x2;
        T dy = y1 - y2;
        T dz = z1 - z2;
        T r = std::sqrt(dx * dx + dy * dy + dz * dz);

        check_r_h(r, h);

        if constexpr (std::is_same_v<T, float>) {
            constexpr T pi = static_cast<T>(3.14159265358979323846f);
            T alpha = static_cast<T>(105) / (static_cast<T>(16) * pi * h * h * h);
            return alpha * kernel_r_h(r, h);
        }
        else {
            constexpr T pi = static_cast<T>(std::numbers::pi);
            T alpha = static_cast<T>(105) / (static_cast<T>(16) * pi * h * h * h);
            return alpha * kernel_r_h(r, h);
        }
    }

    // 显式实例化（在实现文件中）
    template class LucyQuarticKernel<float>;
    template class LucyQuarticKernel<double>;
    // 显式实例化函数
    //template float  LucyQuarticKernel<float>::W(float, float, float);
    //template float  LucyQuarticKernel<float>::W(float, float, float, float, float);
    //template float  LucyQuarticKernel<float>::W(float, float, float, float, float, float, float);
    //template double LucyQuarticKernel<double>::W(double, double, double);
    //template double LucyQuarticKernel<double>::W(double, double, double, double, double);
    //template double LucyQuarticKernel<double>::W(double, double, double, double, double, double, double);

} // namespace SPHMath::Kernel