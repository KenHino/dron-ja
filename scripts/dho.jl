using Plots
using LaTeXStrings
using Measures

gr()  # backend

# --- パラメータ --------------------------------------------------------
ħω   = 1.0
ΔQ   = 1.0
ΔV   = 0.8
λ    = 0.5 * ħω * ΔQ^2

VG(Q) = 0.5 * ħω * Q.^2
VE(Q) = 0.5 * ħω * (Q .- ΔQ).^2 .+ ΔV

Qmin, Qmax = -1.5, 2.5
Qs   = range(Qmin, Qmax; length=400)
VEv  = VE.(Qs)
VGv  = VG.(Qs)
ymax = maximum(VEv)
ymin = -0.4

# エネルギー値
E_GS_min           = VG(0.0)
E_ES_min           = VE(ΔQ)
E_ES_vert          = VE(0.0)
E_GS_vert_from_ES  = VG(ΔQ)

# --- 基本プロット ------------------------------------------------------
p = plot(
    Qs, VGv,
    color = :black, lw = 4,
    label = "",
    xlabel = L"\mathrm{Dimensionless\ coordinate}\ Q",
    ylabel = "",                    # y 軸ラベル削除
    legend = false,
    xticks = false, yticks = false,
    grid = false,
    size = (500, 400),
    right_margin = 9mm,
    bottom_margin = 6mm,
    framestyle = :none,
)

plot!(
    p, Qs, VEv,
    color = :black, lw = 4, ls = :dash,
    label = "",
)

ylims!(p, ymin, ymax + 0.5)


# --- 自前の「x軸」と xlabel -------------------------------------------
xaxis_y = ymin + 0.10   # 本物の x 軸位置（少し上に）
plot!(p, [Qmin, Qmax], [xaxis_y, xaxis_y],
      color = :black, lw = 3, label = "")

# その少し下にラベルを配置
xlabel_y = xaxis_y - 0.2
xlabel_x = (Qmin + Qmax) / 2
annotate!(p, (xlabel_x, xlabel_y,
              text(L"\mathrm{Dimensionless\ coordinate}\ Q", 15, :center)))

# --- カーブのラベル（式をそのまま） ----------------------------------
xlab = -0.8

# ES
annotate!(p, (xlab,
              VE(xlab) + 0.15,
              text(L"V_\mathrm{ES}(Q)=\dfrac{\hbar\omega}{2}(Q-\Delta Q)^2+\Delta V",
                   9, :left)))

# GS（同じ x、GS の高さに合わせて少し上に）
annotate!(p, (xlab-0.3,
              VG(xlab-0.3) + 0.15,
              text(L"V_\mathrm{GS}(Q)=\dfrac{\hbar\omega}{2}Q^2",
                   9, :left)))

# --- 平衡点の縦線と ΔQ -------------------------------------------------
plot!(p, [0.0, 0.0], [ymin + 0.1, E_GS_min + 0.2],
      color = :black, lw = 1, ls = :dot, label = "")

plot!(p, [ΔQ, ΔQ], [ymin + 0.1, E_ES_min + 0.2],
      color = :black, lw = 1, ls = :dot, label = "")

yΔQ = ymin + 0.15
plot!(p, [(0.0, yΔQ), (ΔQ, yΔQ)], line = :arrow,
      color = :black, lw = 1, label = "")
plot!(p, [(ΔQ, yΔQ), (0.0, yΔQ)], line = :arrow,
      color = :black, lw = 1, label = "")

annotate!(p, (ΔQ / 2, yΔQ + 0.1,
              text(L"\Delta Q", 10, :center)))

# --- 垂直励起（太い矢印） ----------------------------------------------
plot!(p, [(0.0, E_GS_min), (0.0, E_ES_vert)],
      line = :arrow, color = :black, lw = 4, label = "")

plot!(p, [(ΔQ, E_ES_min), (ΔQ, E_GS_vert_from_ES)],
      line = :arrow, color = :black, lw = 4, label = "")

# --- λ（右側） ---------------------------------------------------------
xλ1, xλ2 = 1.3, 2.1
plot!(p, [xλ1, xλ2], [E_ES_min, E_ES_min],
      color = :black, lw = 1, label = "")
plot!(p, [xλ1, xλ2], [E_ES_vert, E_ES_vert],
      color = :black, lw = 1, label = "")

xλ_arrow = xλ2 + 0.05
plot!(p, [(xλ_arrow, E_ES_min), (xλ_arrow, E_ES_vert)],
      line = :arrow, color = :black, lw = 1, label = "")
plot!(p, [(xλ_arrow, E_ES_vert), (xλ_arrow, E_ES_min)],
      line = :arrow, color = :black, lw = 1, label = "")

annotate!(p, (xλ_arrow + 0.08,
              (E_ES_min + E_ES_vert) / 2,
              text(L"\lambda = \frac{\hbar \omega}{2} \Delta Q^2 ", 10, :left)))

# --- λ（左側） ---------------------------------------------------------
xS1, xS2 = 0.3, 1.1
plot!(p, [xS1, xS2], [E_GS_min, E_GS_min],
      color = :black, lw = 1, label = "")
plot!(p, [xS1, xS2], [E_GS_vert_from_ES, E_GS_vert_from_ES],
      color = :black, lw = 1, label = "")

xS_arrow = xS2 + 0.05
plot!(p, [(xS_arrow, E_GS_min), (xS_arrow, E_GS_vert_from_ES)],
      line = :arrow, color = :black, lw = 1, label = "")
plot!(p, [(xS_arrow, E_GS_vert_from_ES), (xS_arrow, E_GS_min)],
      line = :arrow, color = :black, lw = 1, label = "",
     )

annotate!(p, (xS_arrow + 0.08,
              (E_GS_min + E_GS_vert_from_ES) / 2,
              text(L"\lambda", 10, :left)))

# --- 保存 --------------------------------------------------------------
savefig(p, "dho.pdf")
display(p)
