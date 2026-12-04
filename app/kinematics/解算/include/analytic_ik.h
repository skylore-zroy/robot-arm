/**
 * @file analytic_ik.h
 * @brief 六轴解析逆解统一接口，关节角、米、弧度。
 */
#ifndef ANALYTIC_IK_H
#define ANALYTIC_IK_H

#include "model.h"

#ifdef __cplusplus
extern "C" {
#endif

#define ANALYTIC_MAX_SOLUTIONS 8 /* 当前构型最多有肩、肘、腕各两支，共 8 个离散解 */

/* 解析逆解及选解的返回状态。 */
typedef enum {
    AnalyticOk = 0,             /* 取得候选或完成选解 */
    AnalyticUnsupported,       /* 几何关系不属于已实现的构型 */
    AnalyticUnreachable,       /* 已支持构型的目标在工作空间外 */
    AnalyticSingular          /* 退化分支中未取得有效代表解 */
} AnalyticStatus;

/* 轴线几何关系识别出的机械臂构型，决定采用哪个解析后端。 */
typedef enum {
    AnalyticFamilyUnknown = 0, /* 尚未识别出支持的构型 */
    AnalyticFamilyParallelArmSphericalWrist /* 平行肩肘轴与正交共点球腕 */
} AnalyticFamily;

/* 一组解析关节角，以及该组是否属于奇异解族的代表。 */
typedef struct {
    Real m_q[6];                               /* 一组关节角，归一化到 [-pi, pi] */
    int m_bSingular;                           /* 非零表示此解按奇异邻域处理，自由角选取了一组代表值 */
} AnalyticSolution;

/* 一次解析求解的结果，候选列表前 m_nCount 项有效。 */
typedef struct {
    AnalyticStatus m_status;                   /* 本次操作的返回状态，与函数返回值一致 */
    AnalyticFamily m_family;                   /* 识别出的构型类型 */
    int m_nCount;                              /* 已保存的几何候选解数量 */
    int m_bComplete;                           /* 1 表示成功枚举离散分支，奇异解族置 0 */
    AnalyticSolution m_solutions[ANALYTIC_MAX_SOLUTIONS]; /* 固定容量的候选解数组 */
} AnalyticResult;

/* 根据有效模型分派构型并枚举几何解。固定数组，无初值、无迭代。
 * 调用方保证输入有效、数组容量充足；结果不经回代和限位检查。pResult 必填。
 */
AnalyticStatus IkAnalytic(
    const Model *pModel /* 输入，当前机械臂的几何与限位配置 */,
    const Real TTarget[4][4] /* 输入，目标工具相对基座的齐次位姿，位置单位 m */,
    AnalyticResult *pResult /* 输出，本次求解的状态与结果 */);

/* 按参考角选择最近分支，并选择最靠近参考角的 2*pi 周期表示。 */
AnalyticStatus AnalyticSelect(
    const AnalyticResult *pResult /* 输入，已经完成的解析求解结果，状态应为 AnalyticOk */,
    const Real reference[6] /* 输入，选择最近分支所参考的关节角（rad） */,
    Real qOut[6] /* 输出，求得或选定的关节角（rad） */);

#ifdef __cplusplus
}
#endif
#endif
