#pragma once
#include <cmath>
#include <stdexcept>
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

    // 模板化的 LucyQuarticKernel 类
    template<typename T>
    class LucyQuarticKernel
    {
		// 静态断言，确保 T 是浮点类型，包括 float 和 double和 long double
        static_assert(std::is_floating_point_v<T>,
            "LucyQuarticKernel only supports floating point types");

    public:
        /// 1D 核函数
        static T W(T x1, T x2, T h);

        /// 2D 核函数
        static T W(T x1, T y1, T x2, T y2, T h);

        /// 3D 核函数
        static T W(T x1, T y1, T z1,
            T x2, T y2, T z2,
            T h);

    private:
		/// R版本 (归一化距离版本)，没有乘以归一化系数
        static T kernel_R(T R);

		/// r,h 版本, 没有乘以归一化系数
        static T kernel_r_h(T r, T h);

        /// r-h 关系异常检测
        static void check_r_h(T r, T h);

        // 友元声明 - 模板函数
        friend KernelEvalResult<T> LucyQuarticKernelEval<T>(T x1, T x2, T h);

        friend KernelEvalResult<T> LucyQuarticKernelEval<T>(T x1, T y1,
            T x2, T y2,
            T h);

        friend KernelEvalResult<T> LucyQuarticKernelEval<T>(T x1, T y1, T z1,
            T x2, T y2, T z2,
            T h);
    };

    // 显式实例化声明（可选，在头文件中声明）
    extern template class LucyQuarticKernel<float>;
    extern template class LucyQuarticKernel<double>;

} // namespace SPHMath::Kernel