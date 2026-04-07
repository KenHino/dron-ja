#!/usr/bin/env julia

using StatsPlots
using LaTeXStrings

# サイト番号 p = 1,...,17
p = 1:17

# r = 0.9999999 の M_p
M_r1 = [
    9, 47, 66, 78, 111, 150, 194, 211, 235,
    236, 239, 236, 208, 148, 104, 58, 9
]

# r = 0.99999999 の M_p
M_r2 = [
    9, 59, 101, 136, 186, 228, 270, 278, 302,
    301, 305, 307, 268, 218, 154, 78, 9
]

default(fmt = :pdf)

plt = plot(
    p, M_r1;
    xlabel = L"\mathrm{site\ index}\ p",
    ylabel = L"\mathrm{bond\ dimension}\ M_p",
    title = "Grid-MPO for 3MR potential of the Eigen cation",
    xticks = 1:17,
    ylims = (0, 340),
    legend = :topright,
    label = L"r = 0.999\;999\;9",
    linecolor = :gray,         # 薄い方 (r が小さい)
    marker = :circle,
    markercolor = :white,
    markerstrokecolor = :gray,
    markersize = 4,
    linewidth = 2,
    grid = :on,
)

plot!(
    plt,
    p, M_r2;
    label = L"r = 0.999\;999\;99",
    linecolor = :black,        # 濃い方 (r が大きい)
    marker = :diamond,
    markercolor = :white,
    markerstrokecolor = :black,
    markersize = 4,
    linewidth = 2,
)

# ===== 最大値の位置に数値を表示 =====
i1 = argmax(M_r1); x1 = p[i1]; y1 = M_r1[i1]
i2 = argmax(M_r2); x2 = p[i2]; y2 = M_r2[i2]

annotate!(plt, x1, y1 + 8,  text(string(y1), :gray,  8, :center))
annotate!(plt, x2, y2 + 8,  text(string(y2), :black, 8, :center))

savefig(plt, "mpo_bond_dimension_vs_site_bw.pdf")
