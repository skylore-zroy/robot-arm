/**
 * @file model.c
 * @brief 模型初始化与几何参数配置。
 */
#include "model.h"
#include "kinematics_math.h"

#include <string.h>

/* g_defaultOps 是全局只读变量，类型 ModelOps 保存三个函数指针。
 * 花括号中的函数名在这里作为函数地址，依次赋给下面注释所指的成员。
 * 多个 Model 对象可以共享这张表，各自的几何参数仍保存在各自对象中。
 */
const ModelOps g_defaultOps = {
    Fk,        /* m_pfnFk 指向 Fk，接收关节角并计算工具位姿 */
    Jacobian,  /* m_pfnJacobian 指向 Jacobian，计算关节速度到空间速度的映射 */
    Ik         /* m_pfnIk 指向 Ik，根据目标位姿和初始角进行 DLS 数值逆解 */
};

/* 初始化空模型 */
void ModelInit(
    Model *pModel /* 输出，待初始化的模型 */)
{
    int nI;                                    /* 当前处理的关节下标，从 0 开始 */


    /* 清空整个模型，随后补入单位变换、默认限位和算法入口。 */
    memset(pModel, 0, sizeof(*pModel));
    Mat4Identity(pModel->m_M);
    /* 给全部 MAX_JOINTS 个关节槽位填入默认参数，nI 依次取 0 到 MAX_JOINTS-1。
     * qMin=-1e30、qMax=1e30 用很宽的角度范围表示默认不限制单轴角度。
     * 这里先初始化数组的全部容量，ModelConfigure 随后按实际关节数写入具体模型参数。
     */
    for (nI = 0; nI < MAX_JOINTS; ++nI) {
        pModel->m_qMin[nI] = (Real)-1e30;   /* 不限位 */
        pModel->m_qMax[nI] = (Real)1e30;    /* 不限位 */
    }
    pModel->m_nCoupledI = -1;               /* 无组合角约束 */
    pModel->m_nCoupledJ = -1;               /* 无组合角约束 */
    pModel->m_fCoupledJSign = (Real)-1;     /* 通用组合角默认采用 q_i-q_j */
    pModel->m_fCoupledMin = (Real)-1e30;
    pModel->m_fCoupledMax = (Real)1e30;
    /* & 取得函数表地址，ModelFk 等入口会沿这个指针找到对应算法。 */
    pModel->m_pOps = &g_defaultOps;
}

/* 配置任意模型 */
void ModelConfigure(
    Model *pModel /* 输出，接收复制后的模型参数 */,
    int nDof /* 输入，实际关节数量，范围 1 到 MAX_JOINTS */,
    const Real M[4][4] /* 输入，零位工具相对基座的 4×4 齐次位姿 */,
    const Real omega[][3] /* 输入，各关节零位单位转轴方向，基座系表达 */,
    const Real v[][3] /* 输入，各关节旋量的线性部分 r×omega，r 的单位 m */,
    const Real qMin[] /* 输入，关节角下限数组（rad），NULL 时使用默认下限 */,
    const Real qMax[] /* 输入，关节角上限数组（rad），NULL 时使用默认上限 */)
{
    int nI;                                    /* 当前处理的关节下标，从 0 开始 */

    /* 先写入默认值，再将调用者提供的轴线与模型参数复制进对象。 */
    ModelInit(pModel);
    pModel->m_nDof = nDof;
    Mat4Copy(M, pModel->m_M);

    for (nI = 0; nI < nDof; ++nI) {
        pModel->m_omega[nI][0] = omega[nI][0];
        pModel->m_omega[nI][1] = omega[nI][1];
        pModel->m_omega[nI][2] = omega[nI][2];
        pModel->m_v[nI][0] = v[nI][0];
        pModel->m_v[nI][1] = v[nI][1];
        pModel->m_v[nI][2] = v[nI][2];

        /* 可选限位数组为 NULL 时，使用默认的宽范围关节限位。 */
        pModel->m_qMin[nI] = (qMin != NULL) ? qMin[nI] : (Real)-1e30;
        pModel->m_qMax[nI] = (qMax != NULL) ? qMax[nI] : (Real)1e30;
    }
}

/* 设置组合角约束 q_i - q_j ∈ [fMinDiff, fMaxDiff] */
void ModelSetCoupled(
    Model *pModel /* 输入输出，写入组合角约束的模型 */,
    int nI /* 输入，组合角约束的第一个关节下标，从 0 开始 */,
    int nJ /* 输入，组合角约束的第二个关节下标，从 0 开始 */,
    Real fMinDiff /* 输入，允许的 q_i-q_j 下限（rad） */,
    Real fMaxDiff /* 输入，允许的 q_i-q_j 上限（rad） */)
{
    pModel->m_nCoupledI = nI;
    pModel->m_nCoupledJ = nJ;
    pModel->m_fCoupledJSign = (Real)-1;
    pModel->m_fCoupledMin = fMinDiff;
    pModel->m_fCoupledMax = fMaxDiff;
}

