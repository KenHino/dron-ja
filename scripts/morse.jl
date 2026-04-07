using Plots
using LaTeXStrings
using Measures


gr()  # backend

# -----------------------------
# パラメータ設定
# -----------------------------
D  = 2.0          # モースポテンシャルの深さ（次元なし）
a  = 1.0          # モースの幅パラメータ
k  = 2D * a^2     # 2次展開の係数が一致するように（V_M ≃ D a^2 Q^2, V_HO = 1/2 k Q^2）

V_HO(Q) = 0.5 * k * Q.^2                  # 調和振動子
V_Morse(Q) = D .* (1 .- exp.(-a .* Q)).^2 # モース（min を Q=0 に）

Qmin, Qmax = -1.0, 3.5
Qs = range(Qmin, Qmax; length=400)

# -----------------------------
# 基本プロット
# -----------------------------
p = plot(
    Qs, V_HO.(Qs),
    color = :black, lw = 3,
    label = "",
    xlabel = L"\mathrm{Nuclear\ coordinate}\ Q",
    ylabel = L"V(Q)\ \mathrm{(energy)}",
    legend = false,
    size = (650, 350),
    yticks=:none,
    xticks=:none,
    left_margin = 5mm,
)

# モースポテンシャル（点線）
plot!(
    p, Qs, V_Morse.(Qs),
    color = :black, lw = 3, ls = :dash,
    label = "",
)

# y 範囲ちょっと余裕をもたせる
ylims!(p, -0.1, maximum(V_Morse.(Qs)) + 0.6)

# -----------------------------
# モースポテンシャル上のグリッド点
# -----------------------------
Qgrid = range(-0.5, 2.0; length=15)
Ygrid = V_Morse.(Qgrid)

scatter!(
    p, Qgrid, Ygrid,
    marker = (:circle, 8),
    color = :black,
    label = "",
)

# -----------------------------
# 曲線のラベル（図の上にテキスト）
# -----------------------------
# 調和振動子（左寄り）
x_ho = 0.2
y_ho = V_HO(x_ho) + 1.2
annotate!(
    p, (x_ho, y_ho,
        text("Taylor expansion", 10, :left))
)

# モースポテンシャル（右寄り）
x_m = 1.5
y_m = V_Morse(x_m) + 0.4
annotate!(
    p, (x_m, y_m,
        text("grid-based", 10, :left))
)

ylims!(p, -0.1, 2.0)
xlims!(p, -0.6, 2.0)

# -----------------------------
# 保存
# -----------------------------
savefig(p, "morse_vs_harmonic.pdf")
display(p)
