/**
 * @file model.h
 * @brief 机械臂模型类与正/逆解接口（Microsoft 命名风格）。
 *
 * 命名约定：
 *   - 类型/函数：PascalCase（Model、Fk）
 *   - 全局变量：g_ 前缀（g_defaultOps）
 *   - 文件内静态变量：s_ 前缀（s_armM）
 *   - 结构体成员：m_ 前缀（m_nDof、m_fPosTol）
 *   - 局部变量：camelCase + 类型前缀（nCount、fValue、pData、bFlag）
 *   - 宏/常量：全大写（MAX_JOINTS）
 *
 * 用法：
 *   Model model;
 *   ModelArm6(&model);
 *   ModelFk(&model, q, T);
 *   ModelIk(&model, TTarget, seed, qOut, &options, &result);
 */
#ifndef MODEL_H
#define MODEL_H

#include <math.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Real 是库内计算用的浮点类型；USE_DOUBLE=0 选 float，=1 选 double。 */
/* SIN/COS 等宏随 Real 精度选择对应的数学函数。 */
/* ---------------- 精度配置 ---------------- */

#ifndef USE_DOUBLE
#define USE_DOUBLE 0 /* 默认使用单精度 */
#endif

#if USE_DOUBLE
typedef double Real; /* 双精度计算类型 */
#define SIN   sin
#define COS   cos
#define SQRT  sqrt
#define FABS  fabs
#define ACOS  acos
#define ATAN2 atan2
#else
typedef float Real; /* 默认单精度计算类型，面向 MCU */
#define SIN   sinf
#define COS   cosf
#define SQRT  sqrtf
#define FABS  fabsf
#define ACOS  acosf
#define ATAN2 atan2f
#endif

/* 三角函数替换钩子（H7 可换成 CMSIS-DSP） */
#ifndef SINF
#define SINF(x) SIN(x)
#endif
#ifndef COSF
#define COSF(x) COS(x)
#endif

#define MAX_JOINTS 8 /* 固定数组容量，实际使用数量由 Model.m_nDof 指定 */
#define PI      3.14159265358979323846 /* 圆周率 */
#define TWO_PI  6.28318530717958647692 /* 一个完整转动周期，单位 rad */
#define RAD2DEG (180.0 / PI) /* 弧度转角度的倍率 */
#define DEG2RAD (PI / 180.0) /* 角度转弧度的倍率 */

/* ---------------- 状态码 ---------------- */

/* Status 表示数值逆解等通用操作的执行结果。 */
typedef enum {
    StatusOk = 0,            /* 成功 */
    StatusMaxIter = 1,       /* 达到最大迭代次数 */
    StatusNumericError = 2,  /* 位姿对数计算失败 */
    StatusSingular = 4       /* 线性方程求解失败 */
} Status;

/* ---------------- 逆解选项 ---------------- */

/* IkOptions 保存一次 DLS 数值逆解的迭代和误差设置。 */
typedef struct {
    int        m_nMaxIter;                     /* 数值逆解允许执行的最大迭代次数 */
    Real  m_fPosTol;                           /* 位置收敛阈值（m） */
    Real  m_fRotTol;                           /* 姿态收敛阈值（rad） */
    Real  m_fDamping;                          /* DLS 阻尼 λ，用于缓和雅可比接近奇异时的关节增量 */
    Real  m_fMaxStep;                          /* 单步最大关节增量（rad） */
} IkOptions;

/* IkResult 保存数值逆解的退出状态、执行次数及最后一次位姿误差。 */
/* ---------------- 逆解结果 ---------------- */

typedef struct {
    Status m_status;                           /* 最终状态 */
    int         m_nIterations;                 /* 实际进入迭代循环的次数 */
    Real   m_fPosError;                        /* 最终位置误差（m） */
    Real   m_fRotError;                        /* 最终姿态误差（rad） */
} IkResult;

/* ---------------- 模型类 ---------------- */

/* 提前声明 Model，使下面的函数指针可以接收 Model 指针。 */
struct Model;

/* ModelOps 把三个算法函数的地址放在一起，供 Model.m_pOps 指向。
 * (*成员名)(参数列表) 声明函数指针；初始化时按成员顺序填入 Fk、Jacobian、Ik。
 * 每个算法都显式接收 pModel，从其中读取当前机械臂的轴线和几何参数。
 */
typedef struct {
    /* 正解函数地址；输入模型和关节角 q（rad），输出工具相对基座的位姿 T（位置 m）。 */
    void (*m_pfnFk)(const struct Model *pModel, const Real q[], Real T[4][4]);
    /* 雅可比函数地址；输入模型和 q，输出空间雅可比 J，前三行为角分量。 */
    void (*m_pfnJacobian)(const struct Model *pModel, const Real q[],
                          Real J[6][MAX_JOINTS]);
    /* 数值逆解函数地址；目标 TTarget、初值 seed、设置 pOptions 输入，qOut 和 pResult 输出。
     * 返回 Status；pOptions=NULL 使用默认设置，pResult=NULL 跳过结果结构写入。 */
    Status (*m_pfnIk)(const struct Model *pModel, const Real TTarget[4][4],
                           const Real seed[], Real qOut[],
                           const IkOptions *pOptions, IkResult *pResult);
} ModelOps;

/* 所有默认初始化的模型共享此只读函数表，三个成员分别绑定 Fk、Jacobian、Ik。 */
extern const ModelOps g_defaultOps;

/* Model 保存一台机械臂的几何、限位和算法入口。
 * 关节下标从 0 开始；数组前 m_nDof 项有效；几何量在零位的基座坐标系表达。
 */
typedef struct Model {
    int        m_nDof;                         /* 实际关节数量，范围 1 到 MAX_JOINTS */
    Real  m_M[4][4];                           /* 所有 q=0 时工具到基座的齐次变换，左上为旋转，第四列为位置（m） */
    Real  m_omega[MAX_JOINTS][3];              /* 第 i 个关节在零位基座系中的单位轴方向，顺序 x/y/z */
    Real  m_v[MAX_JOINTS][3];                  /* 第 i 条轴的旋量线性部分 v=r×omega，r 为轴上一点（m） */
    Real  m_qInitial[MAX_JOINTS];              /* 模型初始关节角（rad），本项目取 [PI,0,0,0,0,0] */
    Real  m_qMin[MAX_JOINTS];                  /* 供调用方使用的关节角下限（rad），算法不读取 */
    Real  m_qMax[MAX_JOINTS];                  /* 供调用方使用的关节角上限（rad），算法不读取 */
    int        m_nCoupledI;                    /* 组合角的第一个关节下标，-1 表示关闭 */
    int        m_nCoupledJ;                    /* 组合角的第二个关节下标，-1 表示关闭 */
    Real  m_fCoupledJSign;                     /* 组合角为 q_i+sign*q_j，-1 表示差，+1 表示和 */
    Real  m_fCoupledMin;                       /* 组合角下限，单位 rad */
    Real  m_fCoupledMax;                       /* 组合角上限，单位 rad */
    const ModelOps *m_pOps;                    /* 当前模型使用的算法函数表地址，默认指向 g_defaultOps */
} Model;

/* 所有接口要求调用方保证指针、数组容量、关节数量及几何参数有效。
 * 算法不校验输入、不检查结果、不执行限位约束；限位字段仅保存供调用方使用。
 */

/* ---------------- 构造 / 配置 ---------------- */

void ModelInit(
    Model *pModel /* 输出，待初始化的模型 */);   /* 初始化空模型 */
void ModelConfigure(
    Model *pModel /* 输出，接收复制后的模型参数 */,
    int nDof /* 输入，实际关节数量，范围 1 到 MAX_JOINTS */,
    const Real M[4][4] /* 输入，零位工具相对基座的 4×4 齐次位姿 */,
    const Real omega[][3] /* 输入，各关节零位单位转轴方向，基座系表达 */,
    const Real v[][3] /* 输入，各关节旋量的线性部分 r×omega，r 的单位 m */,
    const Real qMin[] /* 输入，关节角下限数组（rad），NULL 时使用默认下限 */,
    const Real qMax[] /* 输入，关节角上限数组（rad），NULL 时使用默认上限 */);
void ModelSetCoupled(
    Model *pModel /* 输入输出，写入组合角约束的模型 */,
    int nI /* 输入，组合角约束的第一个关节下标，从 0 开始 */,
    int nJ /* 输入，组合角约束的第二个关节下标，从 0 开始 */,
    Real fMinDiff /* 输入，允许的 q_i-q_j 下限（rad） */,
    Real fMaxDiff /* 输入，允许的 q_i-q_j 上限（rad） */);
/* ---------------- 调用接口 ---------------- */

/* 通过 m_pOps 间接调用算法；pModel、函数表及相应函数指针应已初始化。 */
static inline void ModelFk(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real q[] /* 输入，各关节角（rad），按关节下标排列 */,
    Real T[4][4] /* 输出，工具相对基座的齐次位姿，位置单位 m */)
{
    /* 沿模型的函数表取出正解函数地址，再把模型本身和参数传给它。 */
    pModel->m_pOps->m_pfnFk(pModel, q, T);
}
static inline void ModelJacobian(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real q[] /* 输入，各关节角（rad），按关节下标排列 */,
    Real J[6][MAX_JOINTS] /* 输出，空间雅可比，角分量在前，前 m_nDof 列有效 */)
{
    /* 从同一张函数表中选择雅可比算法。 */
    pModel->m_pOps->m_pfnJacobian(pModel, q, J);
}
static inline Status ModelIk(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    const Real seed[] /* 输入，DLS 初值（rad），NULL 时使用模型的 m_qInitial */,
    Real qOut[] /* 输出，求得或选定的关节角（rad） */,
    const IkOptions *pOptions /* 输入，数值逆解设置，NULL 时使用默认设置 */,
    IkResult *pResult /* 输出，数值逆解状态、迭代次数和误差，允许为 NULL */)
{
    /* 取出数值逆解函数，转交参数并返回它的执行状态。 */
    return pModel->m_pOps->m_pfnIk(pModel, TTarget, seed, qOut, pOptions, pResult);
}

/* 直接调用 */
void Fk(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real q[] /* 输入，各关节角（rad），按关节下标排列 */,
    Real T[4][4] /* 输出，工具相对基座的齐次位姿，位置单位 m */); /* 正解 */
void Jacobian(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real q[] /* 输入，各关节角（rad），按关节下标排列 */,
    Real J[6][MAX_JOINTS] /* 输出，6×MAX_JOINTS 空间雅可比，前三行为角分量，前 m_nDof 列有效 */); /* 雅可比 */
Status Ik(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    const Real seed[] /* 输入，DLS 初值（rad），NULL 时使用模型的 m_qInitial */,
    Real qOut[] /* 输出，求得或选定的关节角（rad） */,
    const IkOptions *pOptions /* 输入，数值逆解设置，NULL 时使用默认设置 */,
    IkResult *pResult /* 输出，数值逆解状态、迭代次数和误差，允许为 NULL */);

/* 默认数值逆解设置与本项目模型配置。 */
void IkOptionsDefault(
    IkOptions *pOptions /* 输出，接收数值逆解默认设置 */); /* 默认逆解选项 */

void ModelArm6(
    Model *pModel /* 输出，待填入本项目六轴参数的模型 */); /* 本项目六轴模型 */

#ifdef __cplusplus
}
#endif

#endif /* MODEL_H */
