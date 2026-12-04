/**
 * @file inverse_kinematics.c
 * @brief 阻尼最小二乘（DLS）数值逆解。
 *
 * 每步：误差旋量 V = log(T_target * T^-1)；
 *       解 (J J^T + λ^2 I) y = V，dq = J^T y；
 *       限制迭代步长，更新 q；收敛判断属于算法终止条件。
 */
#include "model.h"
#include "kinematics_math.h"

/* 三维向量长度 */
static Real Norm3(
    const Real v[3] /* 输入，待计算欧氏长度的三维向量 */)
{
    return SQRT(v[0] * v[0] + v[1] * v[1] + v[2] * v[2]);
}

/* 位置误差（m）+ 姿态误差（rad） */
static void PoseError(
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    const Real TCurrent[4][4] /* 输入，当前工具相对基座的齐次位姿，位置单位 m */,
    Real *pFPosError /* 输出，目标与当前工具位置的欧氏距离（m） */,
    Real *pFRotError /* 输出，目标与当前姿态的旋转角误差（rad） */)
{
    Real Rerr[3][3];                           /* 姿态差 R_target * R_current^T */
    Real w[3];                                 /* 旋转向量（这里只用角度） */
    Real dp[3];                                /* 目标位置减当前位置的三维向量，在基座系中表达（m） */
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */
    int nK;                                    /* 内积下标 */

    dp[0] = TTarget[0][3] - TCurrent[0][3];
    dp[1] = TTarget[1][3] - TCurrent[1][3];
    dp[2] = TTarget[2][3] - TCurrent[2][3];
    *pFPosError = Norm3(dp);

    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            Real fSum = (Real)0;               /* 累加器 */
            for (nK = 0; nK < 3; ++nK) {
                fSum += TTarget[nI][nK] * TCurrent[nJ][nK];
            }
            Rerr[nI][nJ] = fSum;
        }
    }
    *pFRotError = So3Log(Rerr, w);
}

/* 默认逆解选项 */
void IkOptionsDefault(
    IkOptions *pOptions /* 输出，接收数值逆解默认设置 */)
{
    pOptions->m_nMaxIter = 60;                /* 最大迭代次数 */
    pOptions->m_fPosTol = (Real)1e-4;    /* 位置阈值 0.1 mm */
    pOptions->m_fRotTol = (Real)1e-3;    /* 姿态阈值约 0.06° */
    pOptions->m_fDamping = (Real)0.02;   /* 阻尼 λ */
    pOptions->m_fMaxStep = (Real)0.25;   /* 单步最大关节增量 */
}

/* 数值逆解 */
Status Ik(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    const Real seed[] /* 输入，DLS 初值（rad），NULL 时使用模型的 m_qInitial */,
    Real qOut[] /* 输出，求得或选定的关节角（rad） */,
    const IkOptions *pOptions /* 输入，数值逆解设置，NULL 时使用默认设置 */,
    IkResult *pResult /* 输出，数值逆解状态、迭代次数和误差，允许为 NULL */)
{
    IkOptions options;                 /* 本次使用的逆解设置，从调用者复制或填入默认值 */
    IkResult result;                   /* 本地结果记录，退出时写入调用者提供的 pResult */
    Real q[MAX_JOINTS];                        /* 当前迭代使用的关节角，只有前 m_nDof 项有效（rad） */
    Real T[4][4];                              /* 由当前关节角正解得到的工具相对基座位姿 */
    int nI;                                    /* 关节下标 */
    int nR;                                    /* 行 */
    int nC;                                    /* 列 */
    int nK;                                    /* 求和下标 */
    Status status = StatusMaxIter;             /* 默认未收敛 */

    result.m_status = StatusMaxIter;
    result.m_nIterations = 0;
    result.m_fPosError = (Real)1e30;
    result.m_fRotError = (Real)1e30;

    if (pOptions != NULL) {
        options = *pOptions;
    } else {
        IkOptionsDefault(&options);
    }
    for (nI = 0; nI < pModel->m_nDof; ++nI) {
        q[nI] = (seed != NULL) ? seed[nI] : pModel->m_qInitial[nI];
    }

    /* nIt 是从 0 开始的迭代编号，每轮先检查误差，再计算关节增量。 */
    for (int nIt = 0; nIt < options.m_nMaxIter; ++nIt) {
        Real fPosError;                        /* 目标与当前工具位置的欧氏距离（m） */
        Real fRotError;                        /* 目标与当前工具姿态之间的最短旋转角（rad） */
        Real Tinv[4][4];                       /* 当前位姿的逆 */
        Real Terr[4][4];                       /* T_target * T^-1 */
        Real Verr[6];                          /* 六维误差，前三项为旋转向量，后三项为位姿对数的线性部分 */
        Real J[6][MAX_JOINTS];                 /* 当前关节角下的空间雅可比，用于将位姿误差换成关节增量 */
        Real A[6][6];                          /* J J^T + λ^2 I */
        Real y[6];                             /* 解线性方程所得的中间向量，随后通过 J 转置得到 dq */
        Real dq[MAX_JOINTS];                   /* 本次准备加到各关节角上的增量（rad） */
        Real fMaxDq = (Real)0;                 /* 最大增量绝对值 */
        Real fLambda2 = options.m_fDamping * options.m_fDamping; /* λ^2 */

        result.m_nIterations = nIt + 1;

        Fk(pModel, q, T);
        PoseError(TTarget, T, &fPosError, &fRotError);
        result.m_fPosError = fPosError;
        result.m_fRotError = fRotError;

        if (fPosError <= options.m_fPosTol && fRotError <= options.m_fRotTol) {
            status = StatusOk;
            break;
        }

        /* 六维误差，前三项为旋转向量，后三项为位姿对数的线性部分 */
        Mat4RigidInverse(T, Tinv);
        Mat4Mul(TTarget, Tinv, Terr);
        if (Se3Log(Terr, Verr) != 0) {
            status = StatusNumericError;
            break;
        }

        Jacobian(pModel, q, J);

        /* A = J J^T + λ^2 I */
        for (nR = 0; nR < 6; ++nR) {
            for (nC = 0; nC < 6; ++nC) {
                Real fSum = (Real)0;           /* 累加器 */
                for (nK = 0; nK < pModel->m_nDof; ++nK) {
                    fSum += J[nR][nK] * J[nC][nK];
                }
                A[nR][nC] = fSum;
            }
            A[nR][nR] += fLambda2;
        }

        /* 解 y，再 dq = J^T y */
        if (Solve6(A, Verr, y) != 0) {
            status = StatusSingular;
            break;
        }
        for (nI = 0; nI < pModel->m_nDof; ++nI) {
            Real fSum = (Real)0;               /* 累加器 */
            for (nK = 0; nK < 6; ++nK) {
                fSum += J[nK][nI] * y[nK];
            }
            dq[nI] = fSum;
            {
                Real fAbs = FABS(dq[nI]);      /* 当前增量绝对值 */
                if (fAbs > fMaxDq) fMaxDq = fAbs;
            }
        }

        /* 步长限制 */
        if (fMaxDq > options.m_fMaxStep) {
            Real fScale = options.m_fMaxStep / fMaxDq; /* 对所有关节增量统一缩放，使最大单轴增量满足步长上限 */
            for (nI = 0; nI < pModel->m_nDof; ++nI) {
                dq[nI] *= fScale;
            }
        }

        /* 直接更新关节角，物理限位由调用方处理。 */
        for (nI = 0; nI < pModel->m_nDof; ++nI) {
            q[nI] += dq[nI];
        }
    }

    /* 最终误差 */
    {
        Real fPosError;                        /* 目标与当前工具位置的欧氏距离（m） */
        Real fRotError;                        /* 目标与当前工具姿态之间的最短旋转角（rad） */

        Fk(pModel, q, T);
        PoseError(TTarget, T, &fPosError, &fRotError);
        result.m_fPosError = fPosError;
        result.m_fRotError = fRotError;
        if (status != StatusOk &&
            fPosError <= options.m_fPosTol && fRotError <= options.m_fRotTol) {
            status = StatusOk;
        }
    }

    for (nI = 0; nI < pModel->m_nDof; ++nI) {
        qOut[nI] = q[nI];
    }
    result.m_status = status;
    if (pResult != NULL) {
        *pResult = result;
    }
    return status;
}
