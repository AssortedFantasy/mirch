#pragma once

#include <array>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace mirch {

// Lifetime stage of every expression in the declarative Physics IR.
// Stage propagates monotonically: stage(op(a, b, ...)) = max(stage(args)).
enum class Stage : uint8_t {
    Const = 0,       // Literal compile-time constant
    Model = 1,       // Stage 1: Model card parameter
    Instance = 2,    // Stage 2: Instance geometry & circuit topology (rails/pins)
    Temperature = 3, // Stage 3: Temperature-dependent values
    Time = 4,        // Stage 4a: Explicit simulation time t
    Bias = 5         // Stage 4b: Dynamic circuit unknowns x (voltages, currents, internal nodes)
};

enum class IrOp : uint8_t {
    // Leaves
    Const = 0,
    Param,
    Time,
    Var,
    // Unary
    Neg,
    Sqrt,
    Exp,
    Expm1,
    Log,
    Log1p,
    Tanh,
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Sinh,
    Cosh,
    Asinh,
    Acosh,
    Atanh,
    Log10,
    Floor,
    Softplus,
    Sigmoid,
    Abs,
    // Binary
    Add,
    Sub,
    Mul,
    Div,
    Pow,
    Atan2,
    Hypot,
    Min,
    Max,
    CmpLt,
    CmpLe,
    CmpGt,
    CmpGe,
    // Ternary
    Select,
    Fma,   // a * b + c
    Fnma,  // c - a * b
    Fms,   // a * b - c
    // Lowered VM load ops (only appear in CompiledKernel bytecode)
    LoadConst,
    LoadHoistedUniform,
    LoadHoistedLane,
    LoadVar,
    LoadTime
};

// Match the contiguous unary section above. Both register liveness
// and instruction emission must use the same operand count.
constexpr bool unary_op(IrOp op) { return IrOp::Neg <= op && op <= IrOp::Abs; }

double eval_scalar_op(IrOp op, double a, double b, double c);

using ExprId = int32_t;
constexpr ExprId kInvalidExpr = -1;

struct IrNode {
    IrOp op = IrOp::Const;
    Stage stage = Stage::Const;
    ExprId a = kInvalidExpr;
    ExprId b = kInvalidExpr;
    ExprId c = kInvalidExpr;
    int32_t index = -1; // Param index or Var index
    double value = 0.0; // Literal value for Const
};

struct PhysicsPort {
    std::string name;
    bool is_internal = false; // Private node appended during model preparation
    bool is_branch = false;   // Extra branch unknown (e.g. inductor current)
    double init_value = 0.0;  // Default seed for internal node
};

struct PhysicsParamDesc {
    std::string name;
    Stage stage = Stage::Model;
    double default_value = 0.0;
    bool positive = false;
    bool nonnegative = false;
    bool differentiable = true;
};

// Optional Newton step-limiting hints (e.g. PN junctions or thermal nodes).
struct DampingHint {
    enum class Kind : uint8_t { Junction, DeltaCap };
    Kind kind = Kind::Junction;
    int pin_p = -1;
    int pin_n = -1;
    double scale = 0.0;   // Thermal voltage * ideality (Junction) or max delta (DeltaCap)
    double knee = 0.0;    // Limiting threshold for junctions
};

class PhysicsGraph;

// Ergonomic declarative expression handle for authoring physical laws once.
class Expr {
    PhysicsGraph* g_ = nullptr;
    ExprId id_ = kInvalidExpr;
public:
    Expr() = default;
    Expr(PhysicsGraph* g, ExprId id) : g_(g), id_(id) {}

    PhysicsGraph* graph() const { return g_; }
    ExprId id() const { return id_; }
    bool valid() const { return g_ != nullptr && id_ != kInvalidExpr; }

    Expr operator-() const;
};

Expr operator+(Expr a, Expr b);
Expr operator+(Expr a, double b);
Expr operator+(double a, Expr b);
Expr operator-(Expr a, Expr b);
Expr operator-(Expr a, double b);
Expr operator-(double a, Expr b);
Expr operator*(Expr a, Expr b);
Expr operator*(Expr a, double b);
Expr operator*(double a, Expr b);
Expr operator/(Expr a, Expr b);
Expr operator/(Expr a, double b);
Expr operator/(double a, Expr b);

Expr operator<(Expr a, Expr b);
Expr operator<(Expr a, double b);
Expr operator<(double a, Expr b);
Expr operator<=(Expr a, Expr b);
Expr operator<=(Expr a, double b);
Expr operator<=(double a, Expr b);
Expr operator>(Expr a, Expr b);
Expr operator>(Expr a, double b);
Expr operator>(double a, Expr b);
Expr operator>=(Expr a, Expr b);
Expr operator>=(Expr a, double b);
Expr operator>=(double a, Expr b);

Expr ir_sqrt(Expr a);
Expr ir_exp(Expr a);
Expr ir_expm1(Expr a);
Expr ir_log(Expr a);
Expr ir_log1p(Expr a);
Expr ir_tanh(Expr a);
Expr ir_softplus(Expr a);
Expr ir_sigmoid(Expr a);
Expr ir_abs(Expr a);
Expr ir_pow(Expr a, Expr b);
Expr ir_pow(Expr a, double b);
Expr ir_min(Expr a, Expr b);
Expr ir_min(Expr a, double b);
Expr ir_max(Expr a, Expr b);
Expr ir_max(Expr a, double b);
Expr ir_select(Expr cond, Expr t_val, Expr f_val);
Expr ir_select(Expr cond, Expr t_val, double f_val);
Expr ir_select(Expr cond, double t_val, Expr f_val);
Expr ir_select(Expr cond, double t_val, double f_val);
Expr ir_clamp(Expr x, Expr lo, Expr hi);
Expr ir_clamp(Expr x, double lo, double hi);

// Stable scalar helpers shared by compile-time constant folding and scalar execution.
double eval_softplus(double x);
double eval_sigmoid(double x);

// SSA DAG with hash-consing CSE, algebraic simplification, and constant folding.
class PhysicsGraph {
    std::vector<IrNode> nodes_;
    struct NodeKey {
        IrOp op;
        ExprId a, b, c;
        int32_t index;
        uint64_t val_bits;
        bool operator==(const NodeKey& o) const = default;
    };
    struct NodeKeyHash {
        size_t operator()(const NodeKey& k) const noexcept;
    };
    std::unordered_map<NodeKey, ExprId, NodeKeyHash> cse_;

    ExprId intern(const IrNode& node);

public:
    PhysicsGraph();

    size_t size() const { return nodes_.size(); }
    const IrNode& node(ExprId id) const { return nodes_[id]; }
    const std::vector<IrNode>& nodes() const { return nodes_; }

    Expr constant(double v);
    Expr param(int32_t index, Stage stage);
    Expr time();
    Expr var(int32_t index);

    Expr unary(IrOp op, ExprId a);
    Expr binary(IrOp op, ExprId a, ExprId b);
    Expr ternary(IrOp op, ExprId a, ExprId b, ExprId c);

    bool is_const(ExprId id, double* out = nullptr) const;
    bool is_zero(ExprId id) const;
    bool is_one(ExprId id) const;

    // Exact Symbolic Forward-Mode AD with respect to one leaf (Var, Time, or Param).
    // Returns a vector mapping every node id in [0, N_before) to its derivative ExprId.
    std::vector<ExprId> diff_forward_var(int32_t var_index);
    // A positive stride advances each live variable to its next time
    // derivative in [v, v', v'', ...]. Otherwise hold variables fixed.
    std::vector<ExprId> diff_forward_time(int32_t derivative_stride = 0);
    std::vector<ExprId> diff_forward_param(int32_t param_index);

    // Exact Symbolic Reverse-Mode AD (Adjoint / VJP) from weighted outputs.
    // seeds: pairs of (output_expr_id, weight_expr_id).
    // Returns adjoint ExprId for every node in [0, N_before).
    std::vector<ExprId> diff_reverse(const std::vector<std::pair<ExprId, ExprId>>& seeds);

    // Clone & specialize this graph by substituting known values / pin bindings.
    struct Specialization {
        // Param substitution: if present (has_param_val[p]), substitute Const(param_val[p]).
        std::vector<uint8_t> has_param_val;
        std::vector<double> param_val;
        // Place an imported law's instance parameters after local slots.
        int32_t param_offset = 0;
        // Var substitution:
        //   var_kind[v] == 0: keep live, remapped to var_target[v]
        //   var_kind[v] == 1: substitute constant var_const[v] (grounded pin or folded DC rail)
        std::vector<uint8_t> var_is_const;
        std::vector<int32_t> var_remap;
        // If present, substitute a live input with this destination expression.
        std::vector<ExprId> var_expr;
        std::vector<double> var_const;
        // Whether to hoist Div(a, b) with stage(b) <= Temperature into Mul(a, Div(1, b)).
        bool hoist_recip = true;
    };

    // Builds a simplified, specialized copy of the graph and remaps the requested root ExprIds.
    std::vector<ExprId> specialize_into(PhysicsGraph& dst,
                                        const Specialization& spec,
                                        const std::vector<ExprId>& roots) const;
};

// Builder passed to PhysicsModel::build() so a model author writes F and Q ONCE.
class PhysicsBuilder {
    PhysicsGraph& graph_;
    int num_ports_;
    const std::vector<PhysicsParamDesc>& params_;
    std::unordered_map<std::string, int32_t> param_map_;
    int32_t temp_k_param_ = -1;
    std::vector<ExprId> f_;
    std::vector<ExprId> q_;

public:
    PhysicsBuilder(PhysicsGraph& g, int num_ports,
                   const std::vector<PhysicsParamDesc>& params,
                   int32_t temp_k_param);

    Expr constant(double v) { return graph_.constant(v); }
    Expr var(int port) { return graph_.var(port); }
    Expr time() { return graph_.time(); }
    Expr param(const std::string& name);
    Expr param(int32_t idx);
    Expr temp_k();
    Expr vt(); // k_B * T_K / q

    void add_F(int port, Expr val);
    void add_Q(int port, Expr val);
    void add_branch_F(int p, int n, Expr current);
    void add_branch_Q(int p, int n, Expr charge);

    const std::vector<ExprId>& F() const { return f_; }
    const std::vector<ExprId>& Q() const { return q_; }
};

// Declarative device model definition. Write physical laws ONCE.
struct PhysicsModel {
    std::string id;
    std::vector<PhysicsPort> ports;
    std::vector<PhysicsParamDesc> params; // Last param is always reserved for "__temp_k"
    int32_t temp_k_param = -1;

    // Build F and Q into the PhysicsBuilder.
    std::function<void(PhysicsBuilder&)> build;

    // Optional explicit time breakpoints (e.g. moving capacitor [t0, t1]).
    std::function<void(const std::vector<double>& params, std::vector<double>& out_breaks)> breakpoints;

    // Optional Newton damping hints given resolved parameter values.
    std::function<void(const std::vector<double>& params, std::vector<DampingHint>& out_hints)> damping;

    int num_ports() const { return static_cast<int>(ports.size()); }
    int num_external_ports() const;
    int num_internal_nodes() const;
    int num_branches() const;
    int find_param(const std::string& name) const;
    void finalize(); // Appends __temp_k param if not yet present
};

// Lowered straight-line instruction for the tiled SIMD / scalar VM.
struct VmInstr {
    IrOp op = IrOp::Const;
    uint16_t dst = 0;
    uint16_t a = 0;
    uint16_t b = 0;
    uint16_t c = 0;
    double imm = 0.0; // Used by LoadConst
};

// Output binding from a compiled kernel to a port/derivative slot.
struct OutputSlot {
    int16_t row = -1;       // Local port index (0..num_ports-1)
    int16_t col = -1;       // Local port index (for Jacobian) or param index (for sensitivities)
    bool is_hoisted = false; // If true, value is constant across bias iterations (index into hoisted table)
    bool is_const = false;   // If true, exact compile-time literal (const_val)
    uint16_t slot = 0;       // Register slot (if dynamic) or hoisted slot (if is_hoisted)
    double const_val = 0.0;
};

// Setup instruction evaluated per instance at Stages 1, 2, 3 (outside Newton loop).
struct SetupInstr {
    IrOp op = IrOp::Const;
    Stage stage = Stage::Const;
    int32_t a = -1, b = -1, c = -1;
    int32_t index = -1; // Param index
    double value = 0.0;
};

// Complete compiled kernel for a structural equivalence class of device instances.
// All instances sharing this kernel have the same active feature set and pin topology,
// while geometry/instance/temperature parameters live in SoA hoisted constant lanes.
struct CompiledKernel {
    std::string model_id;
    int num_ports = 0;
    int num_live_vars = 0;
    std::vector<int> live_var_to_port; // Which representative port provides each live var
    std::vector<int> port_to_live_var; // -1 if grounded or folded constant

    // Stage 1-3 setup program producing num_hoisted constants per instance.
    std::vector<SetupInstr> setup_ops;
    std::vector<int32_t> hoisted_src; // Index in setup_ops for each hoisted constant slot
    std::vector<Stage> hoisted_stage; // Exact stage (Model/Instance/Temperature) of each hoisted slot
    int num_hoisted = 0;

    // Stage 4 bias+time straight-line register-allocated program.
    std::vector<VmInstr> bias_ops;
    int num_regs = 0;
    bool uses_time = false;

    // Outputs produced by bias_ops (or hoisted constants if stage <= Temperature):
    std::vector<OutputSlot> out_f;     // One per active (non-grounded) port with nonzero F
    std::vector<OutputSlot> out_q;     // One per active port with nonzero Q
    std::vector<OutputSlot> out_df;    // Structurally nonzero dF[row]/dx[col] (col is live port)
    std::vector<OutputSlot> out_dq;    // Structurally nonzero dQ[row]/dx[col]
    std::vector<OutputSlot> out_dq_dt; // Structurally nonzero explicit dQ[row]/dt

    // Automatically inferred physical properties (exact from IR!).
    bool is_linear = true;
    bool has_charge = false;
    bool has_nonlinear_charge = false;
    bool has_time_varying_charge = false;
    bool has_static_gate_path = false; // For 4-pin MOS: whether F[1] depends on pin 0 or 2

    // Diagnostic stats showing compiler specialization gains.
    size_t primal_ir_nodes = 0;
    size_t specialized_ir_nodes = 0;
    size_t bias_instr_count() const { return bias_ops.size(); }

    // Evaluate Stages 1-3 setup program for one instance parameter vector -> hoisted constants.
    void eval_setup(const std::vector<double>& param_values, std::vector<double>& hoisted_out) const;
};

// Spec describing how to compile a PhysicsModel for a circuit-coupled topology signature.
struct KernelCompileSpec {
    // Stage 1 model-card specialization: which params are fixed to exact constants for dead-feature pruning
    // (e.g. zero features like lambda=0, gamma=0, cgd=0, or exact polarity sign=+-1).
    std::vector<uint8_t> fix_param;
    std::vector<double> fix_param_val;

    // Stage 2 topology specialization:
    //   port_class[p] == -1: grounded pin (V_p = 0)
    //   port_class[p] == -2: folded DC rail constant (V_p = rail_val[p]), column eliminated
    //   port_class[p] >= 0: representative port index (tied pins share the same representative!)
    std::vector<int> port_class;
    std::vector<double> rail_val;
    // Which ports still need their KCL F and Q equations evaluated (true for all non-grounded ports,
    // including folded DC rails so supply current i(Vdd) is exact!).
    std::vector<uint8_t> need_row;

    // Whether to include dQ/dx and dQ/dt in the compiled kernel (false for pure DC-only optimization).
    bool need_q = true;
    bool need_derivatives = true;
};

// Compile a PhysicsModel into a specialized, differentiated, register-allocated CompiledKernel.
CompiledKernel compile_kernel(const PhysicsModel& model, const KernelCompileSpec& spec);

// Compile an exact parameter-sensitivity / adjoint VJP evaluator for a PhysicsModel.
// Given state x, time t, parameters p, and adjoint vectors lambda_f, lambda_q:
// computes:
//   - grad_f_p[k] = sum_r lambda_f[r] * dF[r]/dp[k]
//   - grad_q_p[k] = sum_r lambda_q[r] * dQ[r]/dp[k]
//   - vjp_f_x[j]  = sum_r lambda_f[r] * dF[r]/dx[j]
//   - vjp_q_x[j]  = sum_r lambda_q[r] * dQ[r]/dx[j]
struct AdjointKernel {
    int num_ports = 0;
    int num_params = 0;
    std::vector<int> diff_params; // Parameter indices with differentiable == true
    PhysicsGraph graph;
    std::vector<ExprId> out_vjp_f_x;  // size num_ports
    std::vector<ExprId> out_vjp_q_x;  // size num_ports
    std::vector<ExprId> out_grad_f_p; // size diff_params.size()
    std::vector<ExprId> out_grad_q_p; // size diff_params.size()

    // Evaluate VJP and parameter gradients at one operating state.
    void evaluate(const std::vector<double>& x, double time,
                  const std::vector<double>& params,
                  const std::vector<double>& lambda_f,
                  const std::vector<double>& lambda_q,
                  std::vector<double>* vjp_f_x,
                  std::vector<double>* vjp_q_x,
                  std::vector<double>* grad_f_p,
                  std::vector<double>* grad_q_p) const;
};

AdjointKernel compile_adjoint_kernel(const PhysicsModel& model);

// Compile an exact second-order contraction evaluator (reverse-over-reverse)
// for a PhysicsModel. Given DC operating state x, time t, parameters p,
// left vectors u_f, u_q and right vectors v_f, v_q, computes:
//   - hx_f[m] = d/dx[m] ( sum_{r,j} u_f[r] * (dF[r]/dx[j]) * v_f[j] )
//   - hx_q[m] = d/dx[m] ( sum_{r,j} u_q[r] * (dQ[r]/dx[j]) * v_q[j] )
//   - hp_f[k] = d/dp[k] ( sum_{r,j} u_f[r] * (dF[r]/dx[j]) * v_f[j] )
//   - hp_q[k] = d/dp[k] ( sum_{r,j} u_q[r] * (dQ[r]/dx[j]) * v_q[j] )
struct HessianKernel {
    int num_ports = 0;
    int num_params = 0;
    std::vector<int> diff_params;
    PhysicsGraph graph;
    std::vector<ExprId> out_hx_f; // size num_ports
    std::vector<ExprId> out_hx_q; // size num_ports
    std::vector<ExprId> out_hp_f; // size diff_params.size()
    std::vector<ExprId> out_hp_q; // size diff_params.size()

    void evaluate(const std::vector<double>& x, double time,
                  const std::vector<double>& params,
                  const std::vector<double>& u_f,
                  const std::vector<double>& v_f,
                  const std::vector<double>& u_q,
                  const std::vector<double>& v_q,
                  std::vector<double>* hx_f,
                  std::vector<double>* hx_q,
                  std::vector<double>* hp_f,
                  std::vector<double>* hp_q) const;
};

HessianKernel compile_hessian_kernel(const PhysicsModel& model);

} // namespace mirch
