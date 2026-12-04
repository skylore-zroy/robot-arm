/**
 * @file kinematics_math.c
 * @brief 4x4 矩阵、SO(3)/SE(3)、6x6 线性代数工具（单精度）。
 */
#include "kinematics_math.h"

#include <string.h>

/* 4x4 单位阵 */
void Mat4Identity(
    Real T[4][4] /* 输出，4×4 单位矩阵 */)
{
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */

    for (nI = 0; nI < 4; ++nI) {
        for (nJ = 0; nJ < 4; ++nJ) {
            T[nI][nJ] = (nI == nJ) ? (Real)1 : (Real)0;
        }
    }
}

/* 4x4 拷贝 */
void Mat4Copy(
    const Real src[4][4] /* 输入，待复制的 4×4 矩阵 */,
    Real dst[4][4] /* 输出，接收矩阵副本 */)
{
    memcpy(dst, src, sizeof(Real) * 16u);
}

/* 4x4 乘法：dst = a * b */
void Mat4Mul(
    const Real a[4][4] /* 输入，左侧 4×4 矩阵 */,
    const Real b[4][4] /* 输入，右侧 4×4 矩阵 */,
    Real dst[4][4] /* 输出，a*b，允许与任一输入共用数组 */)
{
    Real tmp[4][4];                            /* 临时结果，避免别名 */
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */
    int nK;                                    /* 内积下标 */

    for (nI = 0; nI < 4; ++nI) {
        for (nJ = 0; nJ < 4; ++nJ) {
            Real fSum = (Real)0;               /* 累加器 */
            for (nK = 0; nK < 4; ++nK) {
                fSum += a[nI][nK] * b[nK][nJ];
            }
            tmp[nI][nJ] = fSum;
        }
    }
    Mat4Copy(tmp, dst);
}

/* 刚体逆：R^-1 = R^T，p^-1 = -R^T p */
void Mat4RigidInverse(
    const Real T[4][4] /* 输入，刚体齐次变换 */,
    Real out[4][4] /* 输出，逆变换，使用与输入独立的数组 */)
{
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */

    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            out[nI][nJ] = T[nJ][nI];
        }
    }
    for (nI = 0; nI < 3; ++nI) {
        out[nI][3] = -(out[nI][0] * T[0][3] + out[nI][1] * T[1][3] + out[nI][2] * T[2][3]);
    }
    out[3][0] = out[3][1] = out[3][2] = (Real)0;
    out[3][3] = (Real)1;
}

/* 反对称矩阵 [w] */
void Skew(
    const Real w[3] /* 输入，三维向量 */,
    Real K[3][3] /* 输出，满足 K*x=w×x 的反对称矩阵 */)
{
    K[0][0] = (Real)0;  K[0][1] = -w[2];      K[0][2] =  w[1];
    K[1][0] =  w[2];         K[1][1] = (Real)0; K[1][2] = -w[0];
    K[2][0] = -w[1];         K[2][1] =  w[0];      K[2][2] = (Real)0;
}

/* Rodrigues：R = I + sin(t)[w] + (1-cos(t))[w]^2 */
void RotExp(
    const Real w[3] /* 输入，单位旋转轴方向 */,
    Real fTheta /* 输入，绕单位转轴旋转的角度（rad） */,
    Real R[3][3] /* 输出，绕 w 旋转 fTheta 的 3×3 旋转矩阵 */)
{
    Real W[3][3];                              /* [w] */
    Real W2[3][3];                             /* [w]^2 */
    Real fS = SINF(fTheta);                    /* sin(t) */
    Real fC = COSF(fTheta);                    /* cos(t) */
    Real fOneC = (Real)1 - fC;/* 1-cos(t) */
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */
    int nK;                                    /* 内积下标 */

    Skew(w, W);

    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            Real fSum = (Real)0;               /* 累加器 */
            for (nK = 0; nK < 3; ++nK) {
                fSum += W[nI][nK] * W[nK][nJ];
            }
            W2[nI][nJ] = fSum;
        }
    }
    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            R[nI][nJ] = ((nI == nJ) ? (Real)1 : (Real)0)
                      + fS * W[nI][nJ] + fOneC * W2[nI][nJ];
        }
    }
}

/* exp([S]t)：绕螺旋轴转 t，纯转动 */
void ScrewExp(
    const Real omega[3] /* 输入，零位基座系单位转轴方向 */,
    const Real v[3] /* 输入，该轴旋量线性部分 r×omega（m） */,
    Real fTheta /* 输入，绕单位转轴旋转的角度（rad） */,
    Real T[4][4] /* 输出，此关节角度产生的 4×4 刚体变换 */)
{
    Real W[3][3];                              /* [omega] */
    Real W2[3][3];                             /* [omega]^2 */
    Real fS = SINF(fTheta);                    /* sin(t) */
    Real fC = COSF(fTheta);                    /* cos(t) */
    Real fOneC = (Real)1 - fC;/* 1-cos(t) */
    Real Wv[3];                                /* [omega] * v */
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */
    int nK;                                    /* 内积下标 */

    Skew(omega, W);

    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            Real fSum = (Real)0;               /* 累加器 */
            for (nK = 0; nK < 3; ++nK) {
                fSum += W[nI][nK] * W[nK][nJ];
            }
            W2[nI][nJ] = fSum;
        }
    }
    for (nI = 0; nI < 3; ++nI) {
        Wv[nI] = W[nI][0] * v[0] + W[nI][1] * v[1] + W[nI][2] * v[2];
    }

    /* 旋转部分 */
    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            T[nI][nJ] = ((nI == nJ) ? (Real)1 : (Real)0)
                      + fS * W[nI][nJ] + fOneC * W2[nI][nJ];
        }
    }
    /* 平移部分 */
    for (nI = 0; nI < 3; ++nI) {
        Real fW2v = W2[nI][0] * v[0] + W2[nI][1] * v[1] + W2[nI][2] * v[2]; /* [omega]^2*v */
        T[nI][3] = fTheta * v[nI] + fOneC * Wv[nI] + (fTheta - fS) * fW2v;
    }
    T[3][0] = T[3][1] = T[3][2] = (Real)0;
    T[3][3] = (Real)1;
}

/* 空间伴随：out = Ad_T * S */
void AdjointMul(
    const Real T[4][4] /* 输入，坐标变换矩阵 */,
    const Real S[6] /* 输入，六维旋量，排列为角分量在前、线性分量在后 */,
    Real out[6] /* 输出，Ad_T*S，使用与 S 独立的数组 */)
{
    Real Rw[3];                                /* R * omega */
    int nI;                                    /* 行 */

    for (nI = 0; nI < 3; ++nI) {
        Rw[nI] = T[nI][0] * S[0] + T[nI][1] * S[1] + T[nI][2] * S[2];
    }
    out[0] = Rw[0];
    out[1] = Rw[1];
    out[2] = Rw[2];
    out[3] = T[1][3] * Rw[2] - T[2][3] * Rw[1]
           + T[0][0] * S[3] + T[0][1] * S[4] + T[0][2] * S[5];
    out[4] = T[2][3] * Rw[0] - T[0][3] * Rw[2]
           + T[1][0] * S[3] + T[1][1] * S[4] + T[1][2] * S[5];
    out[5] = T[0][3] * Rw[1] - T[1][3] * Rw[0]
           + T[2][0] * S[3] + T[2][1] * S[4] + T[2][2] * S[5];
}

/* 旋转矩阵 -> 旋转向量，返回旋转角 */
Real So3Log(
    const Real R[3][3] /* 输入，3×3 旋转矩阵 */,
    Real w[3] /* 输出，旋转轴乘旋转角的三维向量（rad），函数返回角度 */)
{
    Real fTr = R[0][0] + R[1][1] + R[2][2];    /* 旋转矩阵的迹，用于计算 cos(theta) */
    Real fC = (Real)0.5 * (fTr - (Real)1);     /* cos(theta) */
    Real svec[3];                              /* 0.5*vee(R-R^T) */
    Real fS;                                   /* 反对称部分向量的长度，用于计算 sin(theta) 的非负幅值 */
    int nK;                                    /* 接近 180° 时选取最大对角元对应的列，以稳定提取旋转轴 */

    svec[0] = (Real)0.5 * (R[2][1] - R[1][2]);
    svec[1] = (Real)0.5 * (R[0][2] - R[2][0]);
    svec[2] = (Real)0.5 * (R[1][0] - R[0][1]);
    fS = SQRT(svec[0] * svec[0] + svec[1] * svec[1] + svec[2] * svec[2]);

    if (fC >  (Real)1) fC =  (Real)1;
    if (fC < -(Real)1) fC = -(Real)1;

    if (fS < (Real)1e-7) {
        if (fC > (Real)0) {
            w[0] = w[1] = w[2] = (Real)0;
            return (Real)0;
        }
        /* 接近 pi：用 (R+I) 的列取轴 */
        {
            Real fD0 = R[0][0];                /* 对角元 0 */
            Real fD1 = R[1][1];                /* 对角元 1 */
            Real fD2 = R[2][2];                /* 对角元 2 */
            Real axis[3];                      /* 从 R+I 的选定列提取的旋转轴方向，随后归一化 */
            Real fN;                           /* 模长 */

            nK = 0;
            if (fD1 > fD0) { nK = 1; fD0 = fD1; }
            if (fD2 > fD0) { nK = 2; }
            axis[0] = R[0][nK] + ((nK == 0) ? (Real)1 : (Real)0);
            axis[1] = R[1][nK] + ((nK == 1) ? (Real)1 : (Real)0);
            axis[2] = R[2][nK] + ((nK == 2) ? (Real)1 : (Real)0);
            fN = SQRT(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
            if (fN < (Real)1e-12) {
                w[0] = (Real)PI; w[1] = w[2] = (Real)0;
                return (Real)PI;
            }
            w[0] = axis[0] / fN * (Real)PI;
            w[1] = axis[1] / fN * (Real)PI;
            w[2] = axis[2] / fN * (Real)PI;
            return (Real)PI;
        }
    }

    {
        Real fTheta = ATAN2(fS, fC);           /* 旋转角 */
        Real fScale = fTheta / fS;             /* 缩放到模长 theta */
        w[0] = svec[0] * fScale;
        w[1] = svec[1] * fScale;
        w[2] = svec[2] * fScale;
        return fTheta;
    }
}

/* SE(3) -> 6 维旋量 V=(omega,v) */
int Se3Log(
    const Real T[4][4] /* 输入，待取对数的刚体位姿或位姿误差 */,
    Real V[6] /* 输出，角分量在前、线性分量在后的六维对数旋量 */)
{
    Real R[3][3];                              /* 旋转部分 */
    Real w[3];                                 /* 旋转对数向量，方向为旋转轴，长度为旋转角（rad） */
    Real fTheta;                               /* 旋转角 */
    Real p[3];                                 /* 平移部分 */
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */

    for (nI = 0; nI < 3; ++nI) {
        for (nJ = 0; nJ < 3; ++nJ) {
            R[nI][nJ] = T[nI][nJ];
        }
        p[nI] = T[nI][3];
    }

    fTheta = So3Log(R, w);
    V[0] = w[0];
    V[1] = w[1];
    V[2] = w[2];

    if (fTheta < (Real)1e-6) {
        V[3] = p[0];
        V[4] = p[1];
        V[5] = p[2];
        return 0;
    }

    if (fTheta < (Real)PI - (Real)1e-4) {
        Real W[3][3];                          /* [omega] */
        Real W2[3][3];                         /* [omega]^2 */
        Real fCoeff;                           /* 旋转向量左雅可比逆中 W² 项的系数，用于转换平移对数 */
        Real Wp[3];                            /* [omega]*p */
        Real W2p[3];                           /* [omega]^2*p */
        int nK;                                /* 内积下标 */

        Skew(w, W);
        for (nI = 0; nI < 3; ++nI) {
            for (nJ = 0; nJ < 3; ++nJ) {
                Real fSum = (Real)0;           /* 累加器 */
                for (nK = 0; nK < 3; ++nK) {
                    fSum += W[nI][nK] * W[nK][nJ];
                }
                W2[nI][nJ] = fSum;
            }
            Wp[nI]  = W[nI][0] * p[0] + W[nI][1] * p[1] + W[nI][2] * p[2];
            W2p[nI] = W2[nI][0] * p[0] + W2[nI][1] * p[1] + W2[nI][2] * p[2];
        }
        fCoeff = (Real)1 / (fTheta * fTheta)
               - ((Real)1 + COSF(fTheta)) / ((Real)2 * fTheta * SINF(fTheta));
        for (nI = 0; nI < 3; ++nI) {
            V[3 + nI] = p[nI] - (Real)0.5 * Wp[nI] + fCoeff * W2p[nI];
        }
        return 0;
    }

    /* 当前实现接近 pi 时直接采用平移 p 作为线性分量的近似。 */
    V[3] = p[0];
    V[4] = p[1];
    V[5] = p[2];
    return 0;
}

/* 高斯消元解 6x6：A x = b */
int Solve6(
    Real A[6][6] /* 输入，6×6 系数矩阵，计算使用内部副本 */,
    Real b[6] /* 输入，六维方程右端向量，计算使用内部副本 */,
    Real x[6] /* 输出，方程 A*x=b 的六维解，返回 0 表示成功，-1 表示主元过小 */)
{
    int nI;                                    /* 行 */
    int nJ;                                    /* 列 */
    int nCol;                                  /* 主元列 */
    Real a[6][6];                              /* 系数矩阵的本地副本，消元过程直接修改此数组 */
    Real rhs[6];                               /* 方程右端向量的本地副本，随行变换一起更新 */

    memcpy(a, A, sizeof(a));
    memcpy(rhs, b, sizeof(rhs));

    for (nCol = 0; nCol < 6; ++nCol) {
        int nPiv = nCol;                       /* 当前列中绝对值最大主元所在的行，用于部分选主元 */
        Real fMax = FABS(a[nCol][nCol]);       /* 当前已找到的最大主元绝对值，用于选行和检查近零主元 */

        for (nI = nCol + 1; nI < 6; ++nI) {
            Real fVal = FABS(a[nI][nCol]);     /* 候选主元 */
            if (fVal > fMax) { fMax = fVal; nPiv = nI; }
        }
        if (fMax < (Real)1e-12) {
            return -1;
        }
        if (nPiv != nCol) {
            Real fTmp;                         /* 交换临时量 */
            for (nJ = 0; nJ < 6; ++nJ) {
                fTmp = a[nCol][nJ]; a[nCol][nJ] = a[nPiv][nJ]; a[nPiv][nJ] = fTmp;
            }
            fTmp = rhs[nCol]; rhs[nCol] = rhs[nPiv]; rhs[nPiv] = fTmp;
        }
        for (nI = nCol + 1; nI < 6; ++nI) {
            Real fFactor = a[nI][nCol] / a[nCol][nCol]; /* 消元因子 */
            if (fFactor == (Real)0) continue;
            for (nJ = nCol; nJ < 6; ++nJ) {
                a[nI][nJ] -= fFactor * a[nCol][nJ];
            }
            rhs[nI] -= fFactor * rhs[nCol];
        }
    }
    for (nI = 5; nI >= 0; --nI) {
        Real fSum = rhs[nI];                   /* 回代累加器 */
        for (nJ = nI + 1; nJ < 6; ++nJ) {
            fSum -= a[nI][nJ] * x[nJ];
        }
        x[nI] = fSum / a[nI][nI];
    }
    return 0;
}
