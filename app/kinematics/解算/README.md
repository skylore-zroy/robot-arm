# 旋量正/逆运动学（C，单精度）

本目录实现基于旋量（PoE）的六轴正解与阻尼最小二乘（DLS）数值逆解，面向 STM32H7 等 MCU：

- 默认 **单精度 float**（`Real = float`），不定义 `USE_DOUBLE`；
- 无动态分配、无 STL、固定尺寸数组；
- 模型与算法解耦：先填 `Model`，再调用 `Fk` / `Ik`；
- 模型参数来自 `docs/旋量正解推导.md`（关节角、零位螺旋轴）。

## 算法层职责

所有接口由调用方保证输入有效，包括指针、数组容量、关节数量、单位转轴、刚体位姿和迭代设置。本库负责计算，不进行输入合法性校验、解析候选的正解回代或物理限位检查。

保留求解必需的构型分派、实根存在性、奇异分支、根去重、线性方程主元判断及迭代收敛条件。数值逆解保留阻尼与步长控制，直接更新关节角。模型中的限位数据供调用层使用。

`ModelConfigure` 直接复制参数，返回类型为 `void`；已移除 `ModelCheck`、`AnalyticCheckLimits`，以及数值逆解的 `m_bEnforceLimits`、`m_bEnforceCoupled` 选项。

## 命名规范（Microsoft 风格）

- 类型/函数：PascalCase（`Model`、`Fk`）
- 全局变量：`g_` 前缀（`g_defaultOps`）
- 文件内静态变量：`s_` 前缀（`s_armM`）
- 结构体成员：`m_` 前缀（`m_nDof`、`m_fPosTol`）
- 局部变量：camelCase + 类型前缀（`nCount`、`fValue`、`pData`、`bFlag`）
- 宏/常量：全大写（`MAX_JOINTS`）

## 文件结构

```text
解算/
├── include/                     # 头文件
│   ├── model.h                 # Model + 虚函数表 + 参数配置
│   ├── kinematics_math.h       # 4×4、SO(3)/SE(3) 指数/对数、6×6 线性求解
│   └── analytic_ik.h           # 解析逆解与选解
├── src/                         # C 源文件
│   ├── model.c
│   ├── kinematics_math.c
│   ├── forward_kinematics.c     # 正解 Fk、空间雅可比 Jacobian
│   ├── inverse_kinematics.c     # 阻尼最小二乘逆解 Ik
│   ├── analytic_inverse_kinematics.c # 解析逆解 IkAnalytic
│   └── arm_model.c              # 本项目六轴模型数据（ModelArm6）
└── README.md
```

## 代码导读

| 功能 | 函数 |
| --- | --- |
| 螺旋运动 $\exp([S]\theta)$ | `ScrewExp()` |
| 正解 $T(q)=\prod e^{[S_i]q_i}M$ | `Fk()` |
| 空间雅可比 | `Jacobian()` |
| 误差旋量 $\log(T_\text{target}T^{-1})$ | `Se3Log()` |
| DLS 逆解 | `Ik()` |

关节角为零时的工具位姿由 `M` 定义，正方向遵循对应轴 `omega` 的右手定则。当前零位采用主体折叠姿态。

## 模型类怎么用

填充模型有两种方式：

1. **直接使用本项目模型**：

```c
Model m;
ModelArm6(&m);          /* 填入折叠零位几何、限位和初始角 */
```

2. **换成其他模型**：自己准备数组后调用

```c
Model model;
ModelConfigure(&model, dof, M, omega, v, qMin, qMax);
ModelSetCoupled(&model, i, j, minDiff, maxDiff);   /* 可选：组合角约束 */
```

`Model` 内嵌 `const ModelOps *m_pOps`，类似 C++ 虚函数表；也可以直接调 `ModelFk(...)`、`ModelIk(...)` 这种“成员函数”写法。

## 初始位姿

本项目初始关节角为 `[PI, 0, 0, 0, 0, 0]` rad，对应第 1 轴 180°、其余轴 0°的折叠姿态。`ModelArm6` 将其写入 `Model.m_qInitial`，数值逆解传入 `seed=NULL` 时使用该数组作为初值。通用模型初始化时初始角默认全零，可按模型需要设置。

`M` 和螺旋轴按全零关节角的折叠零位定义。预览模型的默认初始关节角及 `initial` 关键帧均为 `[PI, 0, 0, 0, 0, 0]`，`zero` 关键帧为全零关节角。预览的两根独立限位显示件放入默认隐藏组，夹爪独立显示件已对齐初始工具位姿。

## 正解 / 逆解接口

```c
/* 正解：T = exp([S1]q1) ... exp([S6]q6) * M */
Real q[6] = { ... };
Real T[4][4];
ModelFk(&m, q, T);

/* 逆解：目标位姿 + 种子 + 选项 */
Real seed[6] = { ... };
Real qOut[6];
IkOptions options;
IkResult result;
IkOptionsDefault(&options);
options.m_nMaxIter = 60;
ModelIk(&model, TTarget, seed, qOut, &options, &result);
if (result.m_status == StatusOk) {
    /* qOut 可用 */
}
```

- 所有正逆解接口统一使用关节角 `q`，单位 rad，数组下标从 0 开始；
- 逆解是数值局部解：给一个好种子（上一周期结果、解析球腕解等）收敛更快；
- 默认关节限位来自模型的“计算/显示范围”，不是实测机械限位；
- 本项目肩肘组合限位为 `q[1]+q[2]`。`ModelSetCoupled` 默认配置角度差，本项目将 `m_fCoupledJSign` 设置为 `+1` 表示角度和。

## 移植到 STM32H7

1. **单精度**：保持 `USE_DOUBLE = 0`；不要混入 double 字面量（例如 `1e-4` 写成 `1e-4f`），否则会把代码拖进双精度库。
2. **三角函数**：默认用 `sinf/cosf`；可用 `SINF`/`COSF` 宏替换为 CMSIS-DSP 或查表实现。
3. **内存**：所有数组固定大小（`MAX_JOINTS = 8`），无 malloc；建议把热点代码/数据放 ITCM/DTCM，并开 I/D cache。
4. **实时预算**：6R 一次 FK + 雅可比 + 6×6 DLS 迭代约几十 µs（480 MHz，单精度）；2 ms 周期下用“上一周期解热启动 + 1–3 次迭代”余量充足。
5. **避障**：本库只做运动学；完整自碰撞（MuJoCo 里数千个包络）不要放到 MCU，使用简化胶囊/包围盒或放在上位机。
6. **调试**：逆解返回 `StatusMaxIter`/`StatusSingular` 时保留上一组有效关节角，不要把半成品下发。

## 注意事项

- `omega`、`v`、`M` 定义在**零位、基座系 B**；换模型（改装配、改零位）需要重新提取；
- TCP 在 joint6 轴线上，绕 joint6 旋转不改变 TCP 位置——joint6 零偏要靠姿态测量标定；
- 正解/逆解的结果是几何量，不含实物零偏、背隙、柔性；这些要在标定/辨识后补偿；
- `q_min/q_max` 与组合角约束当前来自模型计算范围，正式使用前应按实物机械限位替换。

## 解析逆解接口

求解思路、公式及源码阅读顺序见 [解析逆解思路](../../../docs/解析逆解思路.md)。

新增 `include/analytic_ik.h` 和 `src/analytic_inverse_kinematics.c`，提供运行时根据 `Model` 轴线参数识别构型、枚举解析候选解的接口。使用现有的关节角、空间螺旋轴及零位工具矩阵约定，采用固定数组和 `Real`。这一版实现几何闭式求解，后续可在同一入口增加其他构型后端。

### 支持范围

当前后端要求六个纯转动关节，并满足以下几何关系。

- 第 1 轴与第 2 轴方向垂直，允许轴线之间存在偏置。
- 第 2、3 轴平行，同向和反向均可。
- 第 4、5、6 轴交于同一个腕心，第 4、5 轴以及第 5、6 轴方向分别垂直。
- 肩到肘、肘到腕心在肩肘平面中的投影长度均非零。

模型可以包含任意刚体基座变换、工具变换和零位角，腕心相对肩肘平面也可以有侧向偏置。接口从 `omega`、`v` 和 `M` 提取这些参数。

构型分派采用方向容差 `1e-5`、轴线距离容差 `1e-6 m`。模型参数和目标位姿的有效性由调用方保证，生成的候选不经正解回代。

腕部夹角使用叉积模长和点积的 `atan2` 计算，绕第 4 轴的角度使用法平面投影计算。腕轴的垂直分量低于 `2e-5`（float）或 `1e-10`（double）时按奇异邻域处理，输出代表解并将 `m_bComplete` 置零。

当前 `ModelArm6` 的第 4、6 轴存在约 3 mm 偏置，调用解析接口将返回 `AnalyticUnsupported`，需要后续增加偏置腕解析后端。

### 求解和换模型

```c
#include "analytic_ik.h"

Model model;
AnalyticResult solutions;
Real target[4][4]; /* 由调用方填入目标刚体位姿 */

/* 可以替换为 ModelConfigure，填入其他机械臂的几何参数。 */
ModelArm6(&model);
AnalyticStatus status = IkAnalytic(&model, target, &solutions);
if (status == AnalyticOk) {
    for (int i = 0; i < solutions.m_nCount; ++i) {
        /* solutions.m_solutions[i].m_q 是一组关节角。 */
    }
}
```

以下参数给出一个属于已支持构型的模型，便于接入接口。长度单位为米，零位时大臂、前臂沿 X 方向，基座轴沿 Z 方向。实际项目应填入自己的几何参数。

```c
const Real M[4][4] = {
    {1, 0, 0, 0.8f}, {0, 1, 0, 0},
    {0, 0, 1, 0.2f}, {0, 0, 0, 1}
};
const Real omega[6][3] = {
    {0, 0, 1}, {0, 1, 0}, {0, 1, 0},
    {1, 0, 0}, {0, 1, 0}, {1, 0, 0}
};
const Real v[6][3] = {
    {0, 0, 0}, {-0.2f, 0, 0}, {-0.2f, 0, 0.4f},
    {0, 0.2f, 0}, {-0.2f, 0, 0.7f}, {0, 0.2f, 0}
};
ModelConfigure(&model, 6, M, omega, v, NULL, NULL);
/* 后续调用仍为 IkAnalytic(&model, target, &solutions)。 */
```

### 分支、奇异位置及限位

非退化位置最多枚举 8 组解，分别来自肩部、肘部和腕部的两支组合。输出角度统一到 `[-pi, pi]`，去除周期重复解。肩轴上的目标、等长连杆完全折叠及腕轴重合时可能出现连续解族，求解器将自由角取零，返回计算得到的代表解，并设置对应的 `m_bSingular`，同时将 `m_bComplete` 置零。该标志为零时，输出仅覆盖代表分支。非零连杆长度等退化限制会在构型识别时返回不支持。

`AnalyticSelect` 按与参考角的周期距离选出最近分支，返回最靠近参考角的整圈表示。求解和选解都不读取限位。应用中的结果验证、限位处理及下发决策由调用层负责。

```c
Real reference[6] = {0, 0, 0, 0, 0, 0};
Real qOut[6];
if (solutions.m_status == AnalyticOk) {
    AnalyticSelect(&solutions, reference, qOut);
    /* qOut 是算法计算结果，交给调用层处理。 */
}
```

`AnalyticOk` 表示已经取得几何候选，`AnalyticUnsupported` 表示尚未实现该构型，`AnalyticUnreachable` 表示已支持构型下没有可用实根，`AnalyticSingular` 表示退化分支中未取得代表解。奇异位置即使取得代表解，也会将 `m_bComplete` 置零。状态描述求解过程，不代表候选已通过应用层验证。

几何子问题分类参考 [IK-Geo 的构型分类与子问题说明](https://github.com/rpiRobotics/ik-geo)。
