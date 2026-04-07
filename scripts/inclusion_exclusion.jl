using Plots
using LaTeXStrings

gr()

# ----------------------------------
# 図の枠（長方形）を少し広げる
# x: ±0.1, y: ±0.2
# ----------------------------------
xmin, xmax = -2.2, 2.2       # 元 -2.0, 2.0
ymin, ymax = -1.7, 2.4       # 元 -1.5, 2.0

p = plot(
    xlim = (xmin, xmax),
    ylim = (ymin, ymax),
    aspect_ratio = :equal,
    legend = false,
    xticks = false,
    yticks = false,
    framestyle = :none,
)

# 長方形の枠線
plot!(p,
    [xmin, xmax, xmax, xmin, xmin],
    [ymin, ymin, ymax, ymax, ymin],
    color = :black, lw = 2, label = ""
)

# ----------------------------------
# 3つの円
# ----------------------------------
r = 1.2
θ = range(0, 2π; length=400)

c1 = (-0.8, 0.0)
c2 = ( 0.8, 0.0)
c3 = ( 0.0, 0.9)

x1 = c1[1] .+ r .* cos.(θ);  y1 = c1[2] .+ r .* sin.(θ)
x2 = c2[1] .+ r .* cos.(θ);  y2 = c2[2] .+ r .* sin.(θ)
x3 = c3[1] .+ r .* cos.(θ);  y3 = c3[2] .+ r .* sin.(θ)

plot!(p, x1, y1, color=:black, lw=2, label="")
plot!(p, x2, y2, color=:black, lw=2, label="")
plot!(p, x3, y3, color=:black, lw=2, label="")

# ----------------------------------
# ラベル（位置は前と同じ）
# ----------------------------------
annotate!(p, ( -1.4, -0.3, text(L"V_1",   12)))
annotate!(p, (  1.4, -0.3, text(L"V_2",   12)))
annotate!(p, (  0.0,  1.7, text(L"V_3",   12)))

annotate!(p, (  0.0, -0.5, text(L"V_{12}", 12)))
annotate!(p, (  0.55,  0.7, text(L"V_{23}", 12)))
annotate!(p, ( -0.55,  0.7, text(L"V_{13}", 12)))

annotate!(p, (  0.0,  0.4, text(L"V_{123}", 12)))

savefig(p, "inclusion_exclusion_3sets_wide.pdf")
display(p)
