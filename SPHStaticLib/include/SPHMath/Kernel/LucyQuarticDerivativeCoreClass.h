#pragma once
#include <cmath>
#include <type_traits>

namespace SPHMath::Kernel
{
    // 前向声明模板化的 KernelEvalResult 结构体
    template<typename T>
    struct KernelEvalResult;

    // 前向声明模板化的 LucyQuarticKernelEval 函数
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T x2, T h);

    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T y1,
        T x2, T y2,
        T h);

    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T y1, T z1,
        T x2, T y2, T z2,
        T h);

    // 模板化的 LucyQuarticDerivativeCore 类
    template<typename T>
    class LucyQuarticDerivativeCore
    {
        static_assert(std::is_floating_point_v<T>,
            "LucyQuarticDerivativeCore only supports floating point types");

    private:
        // 内部私有方法
		//R 版本，没有乘以归一化系数，且没有除以 h²
        static T DerivativeCore_R(T R);
        //R 版本，没有乘以归一化系数，除以 h²
        static T DerivativeCore_r_h(T r, T h);

        // 友元声明 - 模板函数
        friend KernelEvalResult<T> LucyQuarticKernelEval<T>(T x1, T x2, T h);
        friend KernelEvalResult<T> LucyQuarticKernelEval<T>(T x1, T y1,
            T x2, T y2,
            T h);
        friend KernelEvalResult<T> LucyQuarticKernelEval<T>(T x1, T y1, T z1,
            T x2, T y2, T z2,
            T h);

    public:
        // 公开接口
        static T DerivativeCore(T x1, T x2, T h);

        static T DerivativeCore(
            T x1, T y1,
            T x2, T y2,
            T h);

        static T DerivativeCore(
            T x1, T y1, T z1,
            T x2, T y2, T z2,
            T h);
    };

    // 显式实例化声明（可选）
    extern template class LucyQuarticDerivativeCore<float>;
    extern template class LucyQuarticDerivativeCore<double>;

} // namespace SPHMath::Kernel