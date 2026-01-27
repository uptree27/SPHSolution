#include "SPHMath/Kernel/LucyQuarticKernelEvalFunc.h"
#include <stdexcept>
#include <numbers>
#include <type_traits>

namespace SPHMath::Kernel
{
    template<typename T>
    inline void check_r_h(T r, T h)
    {
        static_assert(std::is_floating_point_v<T>,
            "check_r_h only supports floating point types");

        if (h <= static_cast<T>(0))
            throw std::invalid_argument("kernel width h must be > 0");

        if (r < static_cast<T>(0))
            throw std::invalid_argument("distance r must be >= 0");
    }

    // 1D
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T x2, T h)
    {
        T r = std::abs(x1 - x2);
        check_r_h(r, h);

        T alpha = static_cast<T>(5) / (static_cast<T>(4) * h);
        T R = r / h;

        KernelEvalResult<T> res;
        res.W = alpha * LucyQuarticKernel<T>::kernel_R(R);
        res.lambdaxhh = alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_R(R);

        return res;
    }

    // 2D
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T y1,
        T x2, T y2,
        T h)
    {
        T dx = x1 - x2;
        T dy = y1 - y2;
        T r = std::sqrt(dx * dx + dy * dy);
        check_r_h(r, h);

        T alpha = static_cast<T>(5) / (std::numbers::pi_v<T> *h * h);
        T R = r / h;

        KernelEvalResult<T> res;
        res.W = alpha * LucyQuarticKernel<T>::kernel_R(R);
        res.lambdaxhh = alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_R(R);

        return res;
    }

    // 3D
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T y1, T z1,
        T x2, T y2, T z2,
        T h)
    {
        T dx = x1 - x2;
        T dy = y1 - y2;
        T dz = z1 - z2;
        T r = std::sqrt(dx * dx + dy * dy + dz * dz);
        check_r_h(r, h);

        T alpha = static_cast<T>(105) / (static_cast<T>(16) *
            std::numbers::pi_v<T> *h * h * h);
        T R = r / h;

        KernelEvalResult<T> res;
        res.W = alpha * LucyQuarticKernel<T>::kernel_R(R);
        res.lambdaxhh = alpha * LucyQuarticDerivativeCore<T>::DerivativeCore_R(R);

        return res;
    }

    // ÏÔÊ½ÊµÀý»¯
    template KernelEvalResult<float>
        LucyQuarticKernelEval<float>(float x1, float x2, float h);

    template KernelEvalResult<float>
        LucyQuarticKernelEval<float>(float x1, float y1, float x2, float y2, float h);

    template KernelEvalResult<float>
        LucyQuarticKernelEval<float>(float x1, float y1, float z1,
            float x2, float y2, float z2, float h);

    template KernelEvalResult<double>
        LucyQuarticKernelEval<double>(double x1, double x2, double h);

    template KernelEvalResult<double>
        LucyQuarticKernelEval<double>(double x1, double y1,
            double x2, double y2, double h);

    template KernelEvalResult<double>
        LucyQuarticKernelEval<double>(double x1, double y1, double z1,
            double x2, double y2, double z2, double h);
}