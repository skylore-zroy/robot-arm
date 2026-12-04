/**
 * @file forward_kinematics.c
 * @brief 旋量正解与空间雅可比。
 *
 * T(q) = exp([S1]q1) * ... * exp([Sn]qn) * M
 * 雅可比第 i 列 = Ad_{T_{i-1}} * S_i
 */
#include "model.h"
#include "kinematics_math.h"

#include <string.h>

/* 从基座依次累乘各关节的旋量变换，最后乘零位工具位姿 M。 */
void Fk(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real q[] /* 输入，各关节角（rad），按关节下标排列 */,
    Real T[4][4] /* 输出，工具相对基座的齐次位姿，位置单位 m */)
{
    Real acc[4][4];                            /* 已处理关节的变换乘积，初始为单位阵，逐关节更新 */
    Real Ti[4][4];                             /* 当前关节角产生的刚体变换 exp([S_i]*q_i) */
    Real tmp[4][4];                            /* 保存 acc*Ti 或 acc*M 的结果，再写回累积变换或输出 */
    int nI;                                    /* 关节下标 */

    Mat4Identity(acc);
    for (nI = 0; nI < pModel->m_nDof; ++nI) {
        ScrewExp(pModel->m_omega[nI], pModel->m_v[nI], q[nI], Ti); /* exp(S_i q_i) */
        Mat4Mul(acc, Ti, tmp);                                     /* acc *= Ti */
        Mat4Copy(tmp, acc);
    }
    Mat4Mul(acc, pModel->m_M, tmp); /* 最后乘 M */
    Mat4Copy(tmp, T);
}

/* 每列描述一个关节对空间速度的贡献，按 omega 在前、v 在后排列。 */
void Jacobian(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real q[] /* 输入，各关节角（rad），按关节下标排列 */,
    Real J[6][MAX_JOINTS] /* 输出，6×MAX_JOINTS 空间雅可比，前三行为角分量，前 m_nDof 列有效 */)
{
    Real acc[4][4];                            /* 当前关节之前的变换乘积，用于把该关节的零位轴变到当前空间系 */
    Real Ti[4][4];                             /* 当前关节角产生的刚体变换 exp([S_i]*q_i) */
    Real tmp[4][4];                            /* 保存 acc*Ti 或 acc*M 的结果，再写回累积变换或输出 */
    int nI;                                    /* 关节下标 */
    int nR;                                    /* 行下标 */

    memset(J, 0, sizeof(Real) * 6u * MAX_JOINTS);

    Mat4Identity(acc);
    for (nI = 0; nI < pModel->m_nDof; ++nI) {
        Real S[6];                             /* 当前关节零位螺旋轴，S[0..2] 为轴方向，S[3..5] 为线性部分 */
        Real col[6];                           /* 当前关节轴经 Ad_acc 变换后的六维列向量 */

        S[0] = pModel->m_omega[nI][0];
        S[1] = pModel->m_omega[nI][1];
        S[2] = pModel->m_omega[nI][2];
        S[3] = pModel->m_v[nI][0];
        S[4] = pModel->m_v[nI][1];
        S[5] = pModel->m_v[nI][2];

        AdjointMul(acc, S, col); /* 第 i 列 = Ad * S_i */
        for (nR = 0; nR < 6; ++nR) {
            J[nR][nI] = col[nR];
        }

        ScrewExp(pModel->m_omega[nI], pModel->m_v[nI], q[nI], Ti); /* 更新累积变换 */
        Mat4Mul(acc, Ti, tmp);
        Mat4Copy(tmp, acc);
    }
}
