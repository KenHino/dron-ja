#!/usr/bin/env julia

using CSV
using DataFrames
using StatsPlots
using LaTeXStrings
using Measures

# ====== 読み込み ======
df = CSV.read("data.csv", DataFrame; header = false)
rename!(df, [:mol, :bond_dim, :zpe])  # 1: 分子, 2: bond dimension, 3: ZPE

# --- C6H8 系を全部削除する ---
function keep_molecule(mol::AbstractString)
    m = match(r"c(\d+)h(\d+)", mol)  # c6h8_local などを想定
    cnum = parse(Int, m.captures[1])
    return cnum != 6                 # C6H8 を落とす
end

filter!(row -> keep_molecule(row.mol), df)

# ====== ΔZPE = ZPE(m) - ZPE(m=128) ======
ref_df  = filter(:bond_dim => ==(128), df)
ref_zpe = Dict(row.mol => row.zpe for row in eachrow(ref_df))

df.delta_zpe = [row.zpe - ref_zpe[row.mol] for row in eachrow(df)]

# m = 128 は ΔZPE = 0 なので除外
df_plot = filter(:bond_dim => !=(128), df)
sort!(df_plot, [:mol, :bond_dim])

# ====== x軸 ticks (2^n 表記を手書き) ======
bond_dims = sort(unique(df_plot.bond_dim))  # 例: [8, 16, 32, 64]

xtick_label_map = Dict(
    8   => L"2^{3}",
    16  => L"2^{4}",
    32  => L"2^{5}",
    64  => L"2^{6}",
    128 => L"2^{7}",
)

xtick_labels = [get(xtick_label_map, d, L"$d") for d in bond_dims]
xticks = (bond_dims, xtick_labels)

# ====== y軸 ticks (10^0〜10^-5, 補助目盛あり) ======
ymaj_pos  = [1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5]
ymaj_lbls = [L"10^{0}", L"10^{-1}", L"10^{-2}", L"10^{-3}", L"10^{-4}", L"10^{-5}"]

yminor_pos = Float64[]
for p in -1:-1:-5
    for m in 2:9
        push!(yminor_pos, m * 10.0^p)
    end
end

yticks_pos  = vcat(ymaj_pos, yminor_pos)
yticks_lbls = vcat(ymaj_lbls, ["" for _ in 1:length(yminor_pos)])
yticks = (yticks_pos, yticks_lbls)

# ====== 分子ごとの legend ラベルと色 (n が大きいほど黒に近く) ======
# もう n=3 は存在しないので 4〜7 用だけ
color_for_n = Dict(
    4 => :lightgray,
    5 => :gray,
    6 => :darkgray,
    7 => :black,
)

function molecule_info(mol::AbstractString)
    m = match(r"c(\d+)h(\d+)", mol)
    cnum = parse(Int, m.captures[1])
    hnum = parse(Int, m.captures[2])
    n    = cnum ÷ 2                     # C_(2n) H_(2n+2)

    if n == 4
        label = L"\mathrm{C}_{8}\mathrm{H}_{10} \; (n=4)"
    elseif n == 5
        label = L"\mathrm{C}_{10}\mathrm{H}_{12} \; (n=5)"
    elseif n == 6
        label = L"\mathrm{C}_{12}\mathrm{H}_{14} \; (n=6)"
    elseif n == 7
        label = L"\mathrm{C}_{14}\mathrm{H}_{16} \; (n=7)"
    else
        label = L"C_{?}H_{?}"
    end
    color = get(color_for_n, n, :black)

    return label, color, n
end

mols = unique(df_plot.mol)

# n の小さい順に並べる
mols_sorted = sort(collect(mols); by = m -> begin
    _, _, n = molecule_info(m)
    n
end)

# line style & marker を分子ごとに変える
linestyles = [:solid, :dash, :dot, :dashdot, :dashdotdot]
markers    = [:circle, :utriangle, :dtriangle, :diamond, :square, :xcross, :star5]

# ====== プロット ======
default(fmt = :pdf)

plt = plot()

for (i, mol) in enumerate(mols_sorted)
    sub = df_plot[df_plot.mol .== mol, :]

    label, color, _ = molecule_info(mol)
    ls = linestyles[mod1(i, length(linestyles))]
    mk = markers[mod1(i, length(markers))]

    plot!(
        plt,
        sub.bond_dim,
        sub.delta_zpe;
        xscale = :identity,
        yscale = :log10,
        ylims  = (1e-5, 1e0),  # 必要ならここを変えて
        xticks = xticks,
        yticks = yticks,
        xlabel = L"\mathrm{bond\;dimension}\ m",
        ylabel = L"\mathrm{ZPE}\;(m) - \mathrm{ZPE}\;(m=128)\ (\mathrm{cm}^{-1})",
        label  = label,
        linecolor = color,
        linestyle = ls,
        marker = mk,
        markerstrokecolor = color,
        markerstrokewidth = 1.2,
        markercolor = :white,   # 塗りつぶさない
        markersize = 4,
        linewidth = 1,
        legend = :topright,
        grid = :on,
        left_margin = 10mm,
    )
end

savefig(plt, "delta_zpe_log10_bw.pdf")
