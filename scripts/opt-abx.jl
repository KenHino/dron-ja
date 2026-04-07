# ab_landscape.jl

using Printf
using Plots

# ===== モデル設定 =====
# y = A * B * x, ここでは x = 1, 目標 t = 1
const x = 1.0
const t = 1.0

# 損失: L(A,B) = 1/2 (A*B - t)^2
loss(a, b) = 0.5 * (a*b*x - t)^2

# 勾配: dL/dA, dL/dB
function grad(a, b)
    g = (a*b*x - t)          # dL/d(AB) = (AB - t)
    dL_da = g * b * x        # chain rule
    dL_db = g * a * x
    return dL_da, dL_db
end

# ===== 勾配降下の実装 =====

"""
    gd(a0, b0; η=0.1, steps=100)

初期値 (a0, b0) から勾配降下を行い、
(A, B, 損失) の履歴を返す。
"""
function gd(a0, b0; η = 0.1, steps = 100)
    a, b = a0, b0
    ahist = Float64[a]
    bhist = Float64[b]
    lhist = Float64[loss(a, b)]

    for k in 1:steps
        dA, dB = grad(a, b)
        a -= η * dA
        b -= η * dB
        push!(ahist, a)
        push!(bhist, b)
        push!(lhist, loss(a, b))
    end

    return ahist, bhist, lhist
end

# ===== ランドスケープの計算 =====

println("Computing loss landscape...")

a_range = range(-3.0, 3.0, length=200)
b_range = range(-3.0, 3.0, length=200)

Z = [loss(a, b) for b in b_range, a in a_range]  # (b,a) の順で行列を作る

# ===== 勾配降下の軌跡をいくつか計算 =====

inits = [
    (2.5, -1.0),
    (1.0, 0.5),
    (-1.0, 0.5),
]

traj = [gd(a0, b0; η=0.5, steps=80) for (a0, b0) in inits]

# ===== プロット =====

# 1. A-B 平面上の損失等高線 + 軌跡
plt1 = contour(
    a_range, b_range, Z;
    xlabel = "A",
    ylabel = "B",
    title  = "Loss landscape: L(A,B) = 0.5 (AB - 1)^2",
    levels = 20,
    linewidth = 1,
)

# 双曲線 AB = 1 のガイドも描いておく（理論的な最小値の集合）
a_line = range(-3, 3, length=400)
b_line = 1.0 ./ a_line
plot!(plt1, a_line, b_line; linestyle=:dash, color=:black, label="AB = 1")

# 勾配降下の軌跡を重ねる
for (i, (ah, bh, lh)) in enumerate(traj)
    label = @sprintf("traj %d (A0=%.2f, B0=%.2f)", i, inits[i][1], inits[i][2])
    plot!(plt1, ah, bh;
          marker = :circle,
          markersize = 3,
          label = label)
end

xlims!(plt1, -3, 3)
ylims!(plt1, -3, 3)
savefig(plt1, "loss_landscape_with_trajectories.png")
display(plt1)

# 2. 損失の時間発展（1本だけ例としてプロット）
ah, bh, lh = traj[1]
steps = 0:(length(lh)-1)

plt2 = plot(
    steps, lh;
    xlabel = "iteration",
    ylabel = "loss",
    title = "Loss vs iteration (trajectory 1)",
    marker = :circle,
    label = "L"
)
savefig(plt2, "loss_vs_iteration.png")
display(plt2)

println("Done. Close the figures to exit if running in a REPL.")
