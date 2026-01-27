#pragma once
#include "LucyQuarticKernelClass.h"
#include "LucyQuarticDerivativeCoreClass.h"
#include <cmath>
#include <type_traits>

namespace SPHMath::Kernel
{
    // 模板化的 KernelEvalResult 结构体
    template<typename T>
    struct KernelEvalResult
    {
        T W;        // 核函数值
        T lambdaxhh; // 导核核心值
    };

    // 1D 核计算
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T x2, T h);

    // 2D 核计算
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T y1,
        T x2, T y2,
        T h);

    // 3D 核计算
    template<typename T>
    KernelEvalResult<T> LucyQuarticKernelEval(T x1, T y1, T z1,
        T x2, T y2, T z2,
        T h);
}