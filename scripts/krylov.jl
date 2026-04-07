using LinearAlgebra
using IterativeSolvers # 補正方程式 (GMRES) のため
using Random
using Plots
using Printf
using LaTeXStrings

# 例：IPAex（TTF）/ Noto CJK など CJK を含むフォントを指定
const JP_SANS  = "ipaexg"            # ipaexg.ttf（ゴシック）
const JP_SERIF = "ipaexm"            # ipaexm.ttf（明朝）
# mac で Noto CJK を使うなら:
# const JP_SANS  = "NotoSansCJKjp-Regular"
# const JP_SERIF = "NotoSerifCJKjp-Regular"
#
en = false

ENV["GKS_ENCODING"] = "utf8"
ENV["GDFONTPATH"] = "/Library/Fonts:$(homedir())/Library/Fonts:/System/Library/Fonts:/System/Library/Fonts/Supplemental"

gr()  # バックエンドをGRに固定（PyPlotを使わない場合）
# 既定フォントを丸ごと切替（全プロットに効く）
default(
  fontfamily = JP_SANS,
  titlefont  = font(JP_SERIF),
  guidefont  = font(JP_SERIF),
  tickfont   = font(JP_SANS),
  legendfont = font(JP_SANS),
)
# ==========================
# 問題設定
# ==========================
Random.seed!(42)

λ_true = collect(-1.0:0.02:1.0)        # 固有値 10,20,...,1000
λ_true = λ_true #.^3
N = length(λ_true)

# ランダム直交行列 Q で A = Q Λ Qᵀ を作る
Q, _ = qr(randn(N, N))
Q = Matrix(Q)
A = Q * Diagonal(λ_true) * Q'            # 実対称

maxiter = 30

v0 = randn(N)
v0 ./= norm(v0)

# ==========================
# 直交化（Davidson / JD 共通）
# ==========================
function orthogonalize_against!(s::AbstractVector,
                                V::AbstractMatrix, k::Int;
                                reorthogonalize::Bool = true)
    # V[:,1:k] に対して Gram–Schmidt
    npass = reorthogonalize ? 2 : 1
    for _ in 1:npass
        for i in 1:k
            vi = @view V[:, i]
            c = dot(vi, s)
            s .-= c * vi
        end
    end
    return s
end

# ==========================
# 線形作用素版 CG
# ==========================
"""
    cg_linearop(Mv, b; maxiter=50, tol=1e-8)

線形作用素 Mv(x) に対して Mx = b を共役勾配法で解く。
Mv は「x を受け取って M*x を返す関数」。
"""
function cg_linearop(Mv, b; maxiter=50, tol=1e-8)
    n = length(b)
    x = zeros(eltype(b), n)
    r = copy(b)                     # 初期 x=0 → r0 = b
    p = copy(r)
    rsold = dot(r, r)
    if sqrt(rsold) < tol
        return x
    end

    for it in 1:maxiter
        Ap = Mv(p)
        α = rsold / dot(p, Ap)
        x .+= α * p
        r .-= α * Ap
        rsnew = dot(r, r)
        if sqrt(rsnew) < tol
            break
        end
        β = rsnew / rsold
        p .= r .+ β * p
        rsold = rsnew
    end
    return x
end

# ==========================
# Lanczos（3 項再帰＋Ritz ベクトルも計算）
# ==========================
function lanczos(A, v0, m)
    n = length(v0)
    V = zeros(Float64, n, m)
    α = zeros(Float64, m)
    β = zeros(Float64, m-1)

    v_prev = zeros(Float64, n)
    v = copy(v0) / norm(v0)

    evals_list = Vector{Vector{Float64}}(undef, m)
    times_ms   = zeros(Float64, m)

    t0 = time_ns()

    for j in 1:m
        V[:, j] = v

        w = A * v
        α[j] = dot(v, w)
        if j > 1
            w .-= α[j] * v .+ β[j-1] * v_prev
        else
            w .-= α[j] * v
        end

        if j < m
            β[j] = norm(w)
            if β[j] ≈ 0
                break
            end
            v_next = w / β[j]
            v_prev, v = v, v_next
        end

        # 三重対角 T_j の固有値・固有ベクトル
        Tj = SymTridiagonal(@view(α[1:j]), @view(β[1:j-1]))
        ev = eigen(Tj)
        θs = ev.values
        Ys = ev.vectors

        evals_list[j] = sort(θs)

        times_ms[j] = (time_ns() - t0) / 1e6
    end

    return V, evals_list, times_ms
end

# ==========================
# Davidson（対角前処理）
# ==========================
function davidson(A, v0, m)
    n = length(v0)
    V = zeros(Float64, n, m)
    v = copy(v0) / norm(v0)
    V[:, 1] = v

    diagA = diag(A)                     # 対角前処理用
    evals_list = Vector{Vector{Float64}}(undef, m)
    times_ms   = zeros(Float64, m)

    t0 = time_ns()

    for k in 1:m
        Vk = V[:, 1:k]
        H  = Vk' * (A * Vk)
        ev = eigen(Hermitian(H))
        θs = ev.values
        Ys = ev.vectors

        # ground state をターゲット
        idx_min = argmin(θs)
        θ = θs[idx_min]
        u = Vk * Ys[:, idx_min]

        r = A * u - θ * u
        evals_list[k] = sort(θs)

        # k == m && break

        # (D - θI) s ≈ -r
        denom = diagA .- θ
        s = -r ./ (denom .+ 1e-10)

        # 既存部分空間に直交化（共通関数）
        orthogonalize_against!(s, V, k; reorthogonalize=true)

        ns = norm(s)
        # if ns < 1e-12
        #     s = randn(n)
        #     orthogonalize_against!(s, V, k; reorthogonalize=true)
        #     ns = norm(s)
        # end
        s ./= ns
        if k < m
            V[:, k+1] = s
        end
        times_ms[k]   = (time_ns() - t0) / 1e6
    end

    return V, evals_list, times_ms
end

# ==========================
# Jacobi–Davidson
# ==========================
function jacobi_davidson(A, v0, m;
                         cg_maxiter=50, cg_tol=1e-8)
    n = length(v0)
    V = zeros(Float64, n, m)
    v = copy(v0) / norm(v0)
    V[:, 1] = v

    evals_list = Vector{Vector{Float64}}(undef, m)
    times_ms   = zeros(Float64, m)

    t0 = time_ns()

    for k in 1:m
        Vk = V[:, 1:k]
        H  = Vk' * (A * Vk)
        ev = eigen(Hermitian(H))
        θs = ev.values
        Ys = ev.vectors

        idx_min = argmin(θs)         # 最小 Ritz をターゲット
        θ = θs[idx_min]
        u = Vk * Ys[:, idx_min]

        r = A * u - θ * u
        # r .-= u * dot(u, r)          # r ⟂ u を明示的に保証

        evals_list[k] = sort(θs)

        # k == m && break

        # 補正方程式:
        # (I - uuᵀ)(A-θI)(I - uuᵀ)s = -r,  r ⟂ u
        # 行列は作らず、線形作用素として定義
        b = -r
        # write M explicitly for debugging
        core = A - θ * I(N)
        M = core - (core * u) * u' - u * (u' * core) + u * (((u' * core) * u) * u')
        s = gmres(M, b)

        # 念のため u 成分を消す
        # s .-= u * dot(u, s)

        # 既存部分空間 V に直交化（共通関数）
        orthogonalize_against!(s, V, k; reorthogonalize=true)

        ns = norm(s)
        # if ns < 1e-12
        #     s = randn(n)
        #     orthogonalize_against!(s, V, k; reorthogonalize=true)
        #     ns = norm(s)
        # end
        s ./= ns
        if k < m
            V[:, k+1] = s
        end
        times_ms[k]   = (time_ns() - t0) / 1e6
    end

    return V, evals_list, times_ms
end

# ==========================
# 実行
# ==========================
Vl, evals_L, times_L = lanczos(A, v0, maxiter)
Vd, evals_D, times_D               = davidson(A, v0, maxiter)
Vj, evals_J, times_J               = jacobi_davidson(A, v0, maxiter)

Vl, evals_L, times_L = lanczos(A, v0, maxiter)
Vd, evals_D, times_D               = davidson(A, v0, maxiter)
Vj, evals_J, times_J               = jacobi_davidson(A, v0, maxiter)
# ==========================
# プロット
# ==========================
default(markerstrokewidth=0, legendfontsize=6)

function plot_method(evals_list, times_ms; title_str="")
    m = length(evals_list)
    p = scatter(title=title_str,
                xlabel="step",
                ylabel=L"Eigenvalue $E$",
                legend=false,
                left_margin=15Plots.mm,
                ylim=(-1.0, 1.0))

    for k in 1:m
        evals = evals_list[k]
        evals === nothing && continue
        x = fill(k, length(evals))
        # iterationが増えるほど濃いnavyに（0.2から1.0の範囲）
        navy_intensity = 0.2 + 0.8 * (k / m)
        scatter!(p, x, evals; markersize=4, color=RGB(0, 0, navy_intensity))
    end
    return p
end

p1 = plot_method(evals_L, times_L; title_str="Lanczos N=101")
p2 = plot_method(evals_D, times_D; title_str="Davidson N=101")
p3 = plot_method(evals_J, times_J; title_str="Jacobi-Davidson N=101")

# 4枚目のプロット：経過時間と-1.0からの差のlog10
function get_min_eval_diff(evals_list)
    diffs = Float64[]
    for evals in evals_list
        evals === nothing && continue
        min_eval = minimum(evals)
        diff = abs(min_eval - (-1.0))
        push!(diffs, diff > 0 ? log10(diff) : -15.0)  # 0の場合は非常に小さい値
    end
    return diffs
end

diffs_L = get_min_eval_diff(evals_L)
diffs_D = get_min_eval_diff(evals_D)
diffs_J = get_min_eval_diff(evals_J)

steps = 1:maxiter
p4 = plot(title="Convergence Analysis",
          xlabel="step",
          legend=:right,
          ylabel="Time (ms)",
          left_margin=5Plots.mm,
          right_margin=15Plots.mm,
          legendfontsize=10)

# 経過時間（左軸）- navyの濃さと線のスタイルで区別
plot!(p4, steps, times_L, label="Lanczos", color=RGB(0, 0, 0.8), linestyle=:solid, 
      linewidth=2, marker=:circle, markersize=3, markevery=3)
plot!(p4, steps, times_D, label="Davidson", color=RGB(0, 0, 0.5), linestyle=:dash, 
      linewidth=2, marker=:square, markersize=3, markevery=3)
plot!(p4, steps, times_J, label="Jacobi-Davidson", color=RGB(0, 0, 0.3), linestyle=:dot, 
      linewidth=2, marker=:diamond, markersize=3, markevery=3)

# -1.0からの差のlog10（右軸）- 共通のlegendで表示
p4_twin = Plots.twinx(p4)
plot!(p4_twin, steps, diffs_L, label="", 
      color=RGB(0, 0, 0.8), linestyle=:solid, linewidth=2, 
      marker=:circle, markersize=3, markevery=3, ylabel=L"\log_{10} |\min(E) + 1.0|")
plot!(p4_twin, steps, diffs_D, label="", 
      color=RGB(0, 0, 0.5), linestyle=:dash, linewidth=2,
      marker=:square, markersize=3, markevery=3)
plot!(p4_twin, steps, diffs_J, label="", 
      color=RGB(0, 0, 0.3), linestyle=:dot, linewidth=2,
      marker=:diamond, markersize=3, markevery=3)

p_combined = plot(p1, p2, p3, p4; layout=(4,1), size=(950, 1600), 
                  bottom_margin=5Plots.mm, top_margin=5Plots.mm,
                  left_margin=15Plots.mm, right_margin=20Plots.mm)

savefig(p_combined, "lanczos_davidson_jd.pdf")
