/**
 * @file kinematics_math.h
 * @brief 4x4 矩阵、SO(3)/SE(3)、6x6 线性代数工具。
 */
#ifndef KINEMATICS_MATH_H
#define KINEMATICS_MATH_H

#include "model.h"

#ifdef __cplusplus
extern "C" {
#endif

void Mat4Identity(
    Real T[4][4] /* 输出，4×4 单位矩阵 */);           /* 单位阵 */
void Mat4Copy(
    const Real src[4][4] /* 输入，待复制的 4×4 矩阵 */,
    Real dst[4][4] /* 输出，接收矩阵副本 */);           /* 拷贝 */
void Mat4Mul(
    const Real a[4][4] /* 输入，左侧 4×4 矩阵 */,
    const Real b[4][4] /* 输入，右侧 4×4 矩阵 */,
    Real dst[4][4] /* 输出，a*b，允许与任一输入共用数组 */);  /* dst = a * b */
void Mat4RigidInverse(
    const Real T[4][4] /* 输入，刚体齐次变换 */,
    Real out[4][4] /* 输出，逆变换，使用与输入独立的数组 */);   /* 刚体逆 */

void Skew(
    const Real w[3] /* 输入，三维向量 */,
    Real K[3][3] /* 输出，满足 K*x=w×x 的反对称矩阵 */);  /* 反对称矩阵 */
void RotExp(
    const Real w[3] /* 输入，单位旋转轴方向 */,
    Real fTheta /* 输入，绕单位转轴旋转的角度（rad） */,
    Real R[3][3] /* 输出，绕 w 旋转 fTheta 的 3×3 旋转矩阵 */); /* Rodrigues */
void ScrewExp(
    const Real omega[3] /* 输入，零位基座系单位转轴方向 */,
    const Real v[3] /* 输入，该轴旋量线性部分 r×omega（m） */,
    Real fTheta /* 输入，绕单位转轴旋转的角度（rad） */,
    Real T[4][4] /* 输出，此关节角度产生的 4×4 刚体变换 */);  /* exp([S]θ) */
void AdjointMul(
    const Real T[4][4] /* 输入，坐标变换矩阵 */,
    const Real S[6] /* 输入，六维旋量，排列为角分量在前、线性分量在后 */,
    Real out[6] /* 输出，Ad_T*S，使用与 S 独立的数组 */);  /* Ad_T * S */

Real So3Log(
    const Real R[3][3] /* 输入，3×3 旋转矩阵 */,
    Real w[3] /* 输出，旋转轴乘旋转角的三维向量（rad），函数返回角度 */); /* 旋转矩阵 -> 旋转向量 */
int Se3Log(
    const Real T[4][4] /* 输入，待取对数的刚体位姿或位姿误差 */,
    Real V[6] /* 输出，角分量在前、线性分量在后的六维对数旋量 */);   /* SE(3) -> 6 维旋量 */

int Solve6(
    Real A[6][6] /* 输入，6×6 系数矩阵，计算使用内部副本 */,
    Real b[6] /* 输入，六维方程右端向量，计算使用内部副本 */,
    Real x[6] /* 输出，方程 A*x=b 的六维解，返回 0 表示成功，-1 表示主元过小 */); /* 解 6x6 */

#ifdef __cplusplus
}
#endif

#endif /* KINEMATICS_MATH_H */
