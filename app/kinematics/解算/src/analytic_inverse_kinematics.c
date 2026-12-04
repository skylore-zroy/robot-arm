/**
 * @file analytic_inverse_kinematics.c
 * @brief 平行肩肘轴 + 正交球腕的几何解析逆解。
 *
 * 从空间螺旋轴提取轴线，先解腕心，再分解腕部旋转。
 * 保留构型分派与数学退化处理；输入有效性和结果校验由调用方负责。
 */
#include "analytic_ik.h"
#include "kinematics_math.h"

#include <string.h>

#define ANALYTIC_AXIS_TOL ((Real)1e-5f) /* 构型分派和根去重的方向容差 */
#define ANALYTIC_LENGTH_TOL ((Real)1e-6f) /* 判断轴线共点及连杆退化的长度阈值（m） */
#define ANALYTIC_ZERO_TOL ((Real)1e-7f) /* 三角方程振幅接近零的判断阈值 */
#if USE_DOUBLE
#define ANALYTIC_WRIST_TOL ((Real)1e-10)
#else
/* 单精度下，腕心反解与多次旋转积会累积数微弧度的轴向误差。 */
#define ANALYTIC_WRIST_TOL ((Real)2e-5f)
#endif

/* AnalyticGeometry 保存从 Model 提取的解析几何量，供肩肘求解和腕部求解共享。 */
typedef struct {
    Real m_axis[6][3];                         /* 六个关节在零位基座系中的单位轴方向，下标 0..5 */
    Real m_base[3];                            /* 第 1 轴距基座原点最近的点，作为位置计算的参考（m） */
    Real m_shoulder[3];                        /* 第 2 轴上位于肩肘参考平面的肩点（m） */
    Real m_wrist[3];                           /* 第 4、5、6 轴共点的位置，在零位基座系中表达（m） */
    Real m_upper[3];                           /* 肩到肘的平面向量 */
    Real m_fore[3];                            /* 肘到腕心的平面向量 */
    Real m_fLateral;                           /* 腕心相对肩肘平面的侧向偏置 */
    Real m_fElbowSign;                         /* 第 3 轴与第 2 轴同向时取 +1，反向时取 -1 */
} AnalyticGeometry;

/* 三维点积，返回两个向量对应分量乘积之和。 */
static Real AnalyticDot(
    const Real a[3] /* 输入，第一个三维向量 */,
    const Real b[3] /* 输入，第二个三维向量 */)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/* 三维叉积，用临时数组支持输入输出共用内存。 */
static void AnalyticCross(
    const Real a[3] /* 输入，第一个三维向量 */,
    const Real b[3] /* 输入，第二个三维向量 */,
    Real out[3] /* 输出，a×b，允许与输入共用数组 */)
{
    Real tmp[3];                               /* 允许输出与输入重合 */
    tmp[0] = a[1] * b[2] - a[2] * b[1];
    tmp[1] = a[2] * b[0] - a[0] * b[2];
    tmp[2] = a[0] * b[1] - a[1] * b[0];
    memcpy(out, tmp, sizeof(tmp));
}

/* 利用正弦、余弦把任意周期表示归一化到 [-pi, pi]。 */
static Real AnalyticWrap(
    Real fAngle /* 输入，旋转角度（rad） */)
{
    return ATAN2(SINF(fAngle), COSF(fAngle));
}

/* 用轴角旋转矩阵将一个三维向量绕指定单位轴旋转。 */
static void AnalyticRotate(
    const Real axis[3] /* 输入，绕其旋转的单位轴方向 */,
    Real fAngle /* 输入，旋转角度（rad） */,
    const Real in[3] /* 输入，待旋转的三维向量 */,
    Real out[3] /* 输出，旋转后的三维向量，允许与输入共用数组 */)
{
    Real R[3][3];                              /* 轴角旋转 */
    Real tmp[3];                               /* 旋转结果 */
    int nI;                                    /* 行 */
    RotExp(axis, fAngle, R);
    for (nI = 0; nI < 3; ++nI) tmp[nI] = AnalyticDot(R[nI], in);
    memcpy(out, tmp, sizeof(tmp));
}

/* A*cos(q) + B*sin(q) = C，返回 0/1/2 个根，连续解族选 q=0。 */
static int AnalyticTrig(
    Real fA /* 输入，cos(q) 的系数 */,
    Real fB /* 输入，sin(q) 的系数 */,
    Real fC /* 输入，三角方程右端常数 */,
    Real roots[2] /* 输出，最多两个归一化角度根（rad） */,
    int *pSingular /* 输入输出，发现连续解族时置 1，其余情况保留原值 */)
{
    Real fRadius = SQRT(fA * fA + fB * fB);    /* 振幅 */
    Real fRatio;                               /* 余弦值 */
    Real fPhase;                               /* 相位 */
    Real fAngle;                               /* acos 根 */
    if (fRadius < ANALYTIC_ZERO_TOL) {
        if (FABS(fC) > ANALYTIC_ZERO_TOL) return 0;
        roots[0] = (Real)0;
        *pSingular = 1;
        return 1;
    }
    fRatio = fC / fRadius;
    if (fRatio > (Real)1 + ANALYTIC_AXIS_TOL ||
        fRatio < (Real)-1 - ANALYTIC_AXIS_TOL) return 0;
    if (fRatio > (Real)1) fRatio = (Real)1;
    if (fRatio < (Real)-1) fRatio = (Real)-1;
    fPhase = ATAN2(fB, fA);
    fAngle = ACOS(fRatio);
    roots[0] = AnalyticWrap(fPhase + fAngle);
    roots[1] = AnalyticWrap(fPhase - fAngle);
    return FABS(AnalyticWrap(roots[0] - roots[1])) < ANALYTIC_AXIS_TOL ? 1 : 2;
}

/* 按轴线关系分派平行肩肘轴与正交球腕后端，并提取几何量。 */
static AnalyticStatus AnalyticGeometryRead(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    AnalyticGeometry *pGeometry /* 输出，从模型轴线提取的肩肘及球腕几何数据 */)
{
    Real point[6][3];                          /* 每条轴距原点最近的点 */
    Real delta[3];                             /* 两轴参考点差 */
    Real cross[3];                             /* 轴线距离辅助向量 */
    Real fCos;                                 /* 第 4、5 轴夹角余弦 */
    Real fAlong;                               /* 第 4 轴上的交点参数 */
    Real fShift;                               /* 沿肩轴移动到参考平面的距离 */
    int nI;                                    /* 轴 */
    int nJ;                                    /* 分量 */
    if (pModel->m_nDof != 6) return AnalyticUnsupported;
    for (nI = 0; nI < 6; ++nI) {
        Real fNorm2;                           /* 转轴模长平方 */
        for (nJ = 0; nJ < 3; ++nJ) {
            pGeometry->m_axis[nI][nJ] = pModel->m_omega[nI][nJ];
        }
        fNorm2 = AnalyticDot(pModel->m_omega[nI], pModel->m_omega[nI]);
        AnalyticCross(pModel->m_omega[nI], pModel->m_v[nI], point[nI]);
        for (nJ = 0; nJ < 3; ++nJ) point[nI][nJ] /= fNorm2;
    }
    pGeometry->m_fElbowSign = AnalyticDot(pGeometry->m_axis[1], pGeometry->m_axis[2]) >= 0 ?
                              (Real)1 : (Real)-1;
    for (nJ = 0; nJ < 3; ++nJ) {
        if (FABS(pGeometry->m_axis[2][nJ] -
                      pGeometry->m_fElbowSign * pGeometry->m_axis[1][nJ]) > ANALYTIC_AXIS_TOL)
            return AnalyticUnsupported;
    }
    if (FABS(AnalyticDot(pGeometry->m_axis[0], pGeometry->m_axis[1])) > ANALYTIC_AXIS_TOL ||
        FABS(AnalyticDot(pGeometry->m_axis[3], pGeometry->m_axis[4])) > ANALYTIC_AXIS_TOL ||
        FABS(AnalyticDot(pGeometry->m_axis[4], pGeometry->m_axis[5])) > ANALYTIC_AXIS_TOL)
        return AnalyticUnsupported;

    /* 取第 4、5 轴最近点，再检查其到第 5、6 轴的距离。 */
    for (nJ = 0; nJ < 3; ++nJ) delta[nJ] = point[4][nJ] - point[3][nJ];
    fCos = AnalyticDot(pGeometry->m_axis[3], pGeometry->m_axis[4]);
    fAlong = (AnalyticDot(delta, pGeometry->m_axis[3]) -
              fCos * AnalyticDot(delta, pGeometry->m_axis[4])) / ((Real)1 - fCos * fCos);
    for (nJ = 0; nJ < 3; ++nJ)
        pGeometry->m_wrist[nJ] = point[3][nJ] + fAlong * pGeometry->m_axis[3][nJ];
    for (nI = 4; nI < 6; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) delta[nJ] = pGeometry->m_wrist[nJ] - point[nI][nJ];
        AnalyticCross(delta, pGeometry->m_axis[nI], cross);
        if (AnalyticDot(cross, cross) > ANALYTIC_LENGTH_TOL * ANALYTIC_LENGTH_TOL)
            return AnalyticUnsupported;
    }
    memcpy(pGeometry->m_base, point[0], sizeof(point[0]));
    for (nI = 1; nI <= 2; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) delta[nJ] = point[nI][nJ] - point[0][nJ];
        fShift = AnalyticDot(delta, pGeometry->m_axis[1]);
        for (nJ = 0; nJ < 3; ++nJ) point[nI][nJ] -= fShift * pGeometry->m_axis[1][nJ];
    }
    memcpy(pGeometry->m_shoulder, point[1], sizeof(point[1]));
    for (nJ = 0; nJ < 3; ++nJ) delta[nJ] = pGeometry->m_wrist[nJ] - point[2][nJ];
    pGeometry->m_fLateral = AnalyticDot(delta, pGeometry->m_axis[1]);
    for (nJ = 0; nJ < 3; ++nJ) {
        pGeometry->m_upper[nJ] = point[2][nJ] - point[1][nJ];
        pGeometry->m_fore[nJ] = delta[nJ] - pGeometry->m_fLateral * pGeometry->m_axis[1][nJ];
    }
    if (AnalyticDot(pGeometry->m_upper, pGeometry->m_upper) < ANALYTIC_LENGTH_TOL * ANALYTIC_LENGTH_TOL ||
        AnalyticDot(pGeometry->m_fore, pGeometry->m_fore) < ANALYTIC_LENGTH_TOL * ANALYTIC_LENGTH_TOL)
        return AnalyticUnsupported;
    return AnalyticOk;
}

/* 追加候选并去除周期重复根，不做正解回代。 */
static void AnalyticAppend(
    const Real q[6] /* 输入，当前计算得到的六个关节角（rad） */,
    int bSingular /* 输入，当前解是否为奇异解族的代表 */,
    AnalyticResult *pResult /* 输入输出，累计保存候选解 */)
{
    int nI;                                    /* 候选解下标 */
    int nJ;                                    /* 关节下标 */
    for (nI = 0; nI < pResult->m_nCount; ++nI) {
        for (nJ = 0; nJ < 6; ++nJ) {
            if (FABS(AnalyticWrap(q[nJ] - pResult->m_solutions[nI].m_q[nJ])) > ANALYTIC_AXIS_TOL)
                break;
        }
        if (nJ == 6) return;
    }
    memcpy(pResult->m_solutions[pResult->m_nCount].m_q, q, sizeof(Real) * 6u);
    pResult->m_solutions[pResult->m_nCount].m_bSingular = bSingular;
    ++pResult->m_nCount;
}

/* 给定前三轴角度，解腕部 q[3..5] 并保存候选。 */
static void AnalyticWrist(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const AnalyticGeometry *pGeometry /* 输入，已经提取的肩肘与腕部几何参数 */,
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    Real q[6] /* 输入输出，前三轴为已知关节角，后三轴写入当前腕部分支（rad） */,
    int bSingular /* 输入，前序肩肘求解是否已经进入奇异分支 */,
    AnalyticResult *pResult /* 输入输出，累计计算得到的肩肘腕组合解 */)
{
    Real R[4][4];                              /* 去掉前三轴和零位工具旋转后，腕部需要实现的旋转，使用左上 3×3 */
    Real T03[4][4];                            /* 前三轴旋转的乘积，第四列保持为零，仅用于消除前三轴姿态 */
    Real Ti[4][4];                             /* 单轴旋转 */
    Real inverse[4][4];                        /* 旋转转置 */
    Real tool[4][4];                           /* 零位工具旋转 */
    Real roots[2];                             /* 第 5 轴根 */
    Real a[3];                                 /* 第 6 轴经第 5 轴旋转后的方向，供第 4 轴对准计算使用 */
    Real b[3];                                 /* 目标腕部旋转作用于零位第 6 轴后的方向 */
    Real cross[3];                             /* 叉积 */
    Real final[4][4];                          /* 消除第 4、5 轴旋转后剩余的矩阵，从中提取第 6 轴角 */
    Real zero[3] = {0, 0, 0};                  /* 纯旋转指数的线性部分 */
    Real fPhase;                               /* 零位腕轴夹角的相位 */
    Real fAngle;                               /* 目标腕轴夹角 */
    int nRoots;                                /* 腕部分支数 */
    int nBranch;                               /* 腕部分支 */
    int nI;                                    /* 行或轴 */
    int nJ;                                    /* 列 */
    Mat4Identity(T03);
    for (nI = 0; nI < 3; ++nI) {
        ScrewExp(pGeometry->m_axis[nI], zero, q[nI], Ti);
        Mat4Mul(T03, Ti, T03);
    }
    Mat4Identity(tool);
    for (nI = 0; nI < 3; ++nI)
        for (nJ = 0; nJ < 3; ++nJ) tool[nI][nJ] = pModel->m_M[nJ][nI];
    Mat4RigidInverse(T03, inverse);
    Mat4Mul(inverse, TTarget, R);
    Mat4Mul(R, tool, R);
    for (nI = 0; nI < 3; ++nI) b[nI] = AnalyticDot(R[nI], pGeometry->m_axis[5]);
    AnalyticCross(pGeometry->m_axis[4], pGeometry->m_axis[5], cross);
    fPhase = ATAN2(AnalyticDot(pGeometry->m_axis[3], cross),
                         AnalyticDot(pGeometry->m_axis[3], pGeometry->m_axis[5]));
    /* atan2 保留接近 0/pi 的小角，避免 acos 在单精度下丢失 sin 分量。 */
    AnalyticCross(pGeometry->m_axis[3], b, cross);
    fAngle = ATAN2(SQRT(AnalyticDot(cross, cross)),
                         AnalyticDot(pGeometry->m_axis[3], b));
    roots[0] = AnalyticWrap(fPhase + fAngle);
    roots[1] = AnalyticWrap(fPhase - fAngle);
    nRoots = FABS(AnalyticWrap(roots[0] - roots[1])) < ANALYTIC_WRIST_TOL ? 1 : 2;
    for (nBranch = 0; nBranch < nRoots; ++nBranch) {
        Real fParallel;                        /* 腕轴平行分量 */
        Real perpendicular[3];                 /* 第 6 轴相对第 4 轴的垂直分量 */
        Real aPlane[3];                        /* R5*h6 在第 4 轴法平面上的投影 */
        Real bPlane[3];                        /* 目标腕轴在同一法平面上的投影 */
        Real fTargetParallel;                  /* 目标腕轴的平行分量 */
        int bBranchSingular = bSingular;       /* 当前分支的奇异标志 */
        q[4] = roots[nBranch];
        AnalyticRotate(pGeometry->m_axis[4], q[4], pGeometry->m_axis[5], a);
        fParallel = AnalyticDot(a, pGeometry->m_axis[3]);
        fTargetParallel = AnalyticDot(b, pGeometry->m_axis[3]);
        AnalyticCross(pGeometry->m_axis[3], a, perpendicular);
        for (nI = 0; nI < 3; ++nI) {
            aPlane[nI] = a[nI] - fParallel * pGeometry->m_axis[3][nI];
            bPlane[nI] = b[nI] - fTargetParallel * pGeometry->m_axis[3][nI];
        }
        AnalyticCross(aPlane, bPlane, cross);
        if (AnalyticDot(perpendicular, perpendicular) <
            ANALYTIC_WRIST_TOL * ANALYTIC_WRIST_TOL) {
            q[3] = (Real)0;
            bBranchSingular = 1;
            pResult->m_bComplete = 0;
        } else {
            q[3] = ATAN2(AnalyticDot(pGeometry->m_axis[3], cross),
                               AnalyticDot(aPlane, bPlane));
        }
        ScrewExp(pGeometry->m_axis[3], zero, -q[3], inverse);
        Mat4Mul(inverse, R, final);
        ScrewExp(pGeometry->m_axis[4], zero, -q[4], inverse);
        Mat4Mul(inverse, final, final);
        cross[0] = final[2][1] - final[1][2];
        cross[1] = final[0][2] - final[2][0];
        cross[2] = final[1][0] - final[0][1];
        q[5] = ATAN2(AnalyticDot(pGeometry->m_axis[5], cross),
                           final[0][0] + final[1][1] + final[2][2] - (Real)1);
        for (nI = 0; nI < 6; ++nI) q[nI] = AnalyticWrap(q[nI]);
        AnalyticAppend(q, bBranchSingular, pResult);
    }
}

/* 主入口依次执行几何识别、腕心定位、肩肘枚举、腕部枚举。 */
AnalyticStatus IkAnalytic(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    AnalyticResult *pResult /* 输出，本次求解的状态与结果 */)
{
    AnalyticGeometry geometry; /* 本次模型识别得到的轴方向、肩肘长度、腕心和侧向偏置 */
    Real target[3];                            /* 由目标工具位姿换算得到的目标腕心，相对 m_base 的基座系向量（m） */
    Real offset[3];                            /* 工具原点指向腕心的固定偏置，转换到工具坐标系表达（m） */
    Real delta[3];                             /* 位置差 */
    Real cross[3];                             /* 叉积 */
    Real yaw[2];                               /* 肩部方程给出的最多两个基座回转角（rad） */
    Real q[6] = {0, 0, 0, 0, 0, 0};            /* 当前肩、肘、腕组合的六个关节角，逐段求解填入（rad） */
    Real fUpper;                               /* 大臂平面长度 */
    Real fFore;                                /* 前臂平面长度 */
    Real fInitial;                             /* 零位两连杆的有向夹角 */
    int nYaw;                                  /* 肩部分支数 */
    int nBranch;                               /* 肩部分支 */
    int nI;                                    /* 分量 */
    int nJ;                                    /* 分量 */
    int bSingular = 0;                         /* 肩部连续解族标志 */
    memset(pResult, 0, sizeof(*pResult));
    pResult->m_status = AnalyticGeometryRead(pModel, &geometry);
    if (pResult->m_status != AnalyticOk) return pResult->m_status;
    pResult->m_family = AnalyticFamilyParallelArmSphericalWrist;
    pResult->m_bComplete = 1;
    for (nI = 0; nI < 3; ++nI) delta[nI] = geometry.m_wrist[nI] - pModel->m_M[nI][3];
    for (nI = 0; nI < 3; ++nI) {
        offset[nI] = (Real)0;
        for (nJ = 0; nJ < 3; ++nJ) offset[nI] += pModel->m_M[nJ][nI] * delta[nJ];
    }
    for (nI = 0; nI < 3; ++nI) target[nI] = TTarget[nI][3] + AnalyticDot(TTarget[nI], offset) - geometry.m_base[nI];
    AnalyticCross(geometry.m_axis[0], target, cross);
    nYaw = AnalyticTrig(AnalyticDot(geometry.m_axis[1], target),
                             -AnalyticDot(geometry.m_axis[1], cross), geometry.m_fLateral, yaw, &bSingular);
    if (bSingular) pResult->m_bComplete = 0;
    fUpper = SQRT(AnalyticDot(geometry.m_upper, geometry.m_upper));
    fFore = SQRT(AnalyticDot(geometry.m_fore, geometry.m_fore));
    AnalyticCross(geometry.m_upper, geometry.m_fore, cross);
    fInitial = ATAN2(AnalyticDot(geometry.m_axis[1], cross),
                           AnalyticDot(geometry.m_upper, geometry.m_fore));
    for (nBranch = 0; nBranch < nYaw; ++nBranch) {
        Real plane[3];                         /* 目标腕心在肩部平面的投影 */
        Real elbows[2];                        /* 余弦定理求得的两段平面连杆有向夹角，最多两个（rad） */
        Real fCos;                             /* 余弦定理右端 */
        Real fDirection;                       /* 大臂零位到目标平面向量的角度 */
        int nElbows;                           /* 肘部分支数 */
        int nElbow;                            /* 当前正在计算的肘部根下标 */
        int bElbowSingular = bSingular;        /* 当前肩肘组合是否采用连续解族代表值 */
        q[0] = yaw[nBranch];
        AnalyticRotate(geometry.m_axis[0], -q[0], target, plane);
        for (nI = 0; nI < 3; ++nI)
            plane[nI] += geometry.m_base[nI] - geometry.m_shoulder[nI] - geometry.m_fLateral * geometry.m_axis[1][nI];
        fCos = (AnalyticDot(plane, plane) - fUpper * fUpper - fFore * fFore) / ((Real)2 * fUpper * fFore);
        nElbows = AnalyticTrig((Real)1, (Real)0, fCos, elbows, &bElbowSingular);
        AnalyticCross(geometry.m_upper, plane, cross);
        fDirection = ATAN2(AnalyticDot(geometry.m_axis[1], cross), AnalyticDot(geometry.m_upper, plane));
        if (nElbows > 0 && AnalyticDot(plane, plane) < ANALYTIC_LENGTH_TOL * ANALYTIC_LENGTH_TOL) {
            /* 等长连杆完全折叠，肩俯仰取零作为连续解族代表。 */
            bElbowSingular = 1;
            pResult->m_bComplete = 0;
        }
        for (nElbow = 0; nElbow < nElbows; ++nElbow) {
            q[1] = bElbowSingular && AnalyticDot(plane, plane) < ANALYTIC_LENGTH_TOL * ANALYTIC_LENGTH_TOL ?
                   (Real)0 : fDirection - ATAN2(fFore * SINF(elbows[nElbow]),
                                                          fUpper + fFore * COSF(elbows[nElbow]));
            q[2] = (elbows[nElbow] - fInitial) / geometry.m_fElbowSign;
            AnalyticWrist(pModel, &geometry, TTarget, q, bElbowSingular, pResult);
        }
    }
    if (pResult->m_nCount != 0) {
        pResult->m_status = AnalyticOk;
    } else {
        pResult->m_status = pResult->m_bComplete ? AnalyticUnreachable : AnalyticSingular;
    }
    return pResult->m_status;
}

AnalyticStatus AnalyticSelect(
    const AnalyticResult *pResult /* 输入，已经完成的解析求解结果，状态应为 AnalyticOk */,
    const Real reference[6] /* 输入，选择最近分支所参考的关节角（rad） */,
    Real qOut[6] /* 输出，求得或选定的关节角（rad） */)
{
    Real fBest = (Real)0;                      /* 已遍历分支中最小的周期关节角距离平方和（rad²） */
    int nBest = -1;                            /* 当前最接近参考角的候选下标，-1 表示尚未选到 */
    int nI;                                    /* 分支 */
    int nJ;                                    /* 关节 */
    if (pResult->m_status != AnalyticOk) return pResult->m_status;
    for (nI = 0; nI < pResult->m_nCount; ++nI) {
        Real fDistance = (Real)0;              /* 当前候选与参考角的六轴周期角差平方和（rad²） */
        for (nJ = 0; nJ < 6; ++nJ) {
            Real fDelta;                       /* 当前关节相对参考角的最短周期差，范围 [-pi, pi]（rad） */
            fDelta = AnalyticWrap(pResult->m_solutions[nI].m_q[nJ] - reference[nJ]);
            fDistance += fDelta * fDelta;
        }
        if (nBest < 0 || fDistance < fBest) { nBest = nI; fBest = fDistance; }
    }
    for (nJ = 0; nJ < 6; ++nJ)
        qOut[nJ] = reference[nJ] + AnalyticWrap(pResult->m_solutions[nBest].m_q[nJ] - reference[nJ]);
    return AnalyticOk;
}

