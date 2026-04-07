# Spin-1/2 coupling tree (Nmax=6), monochrome & LaTeX-style labels with rational J ticks.
# Produces PNG/PDF. No seaborn, single plot, only grayscale.

using Plots
using Combinatorics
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


# --------- Style (monochrome, LaTeX-ish) ---------
# pyplot() # Choose a backend that supports the features needed

# --------- Core formulas ---------
function multiplicity_spin_half(N, J)
    """
    Multiplicity m(N,J) for total spin J in (1/2)^{⊗ N}:
    m(N,J) = C(N, N/2 - J) - C(N, N/2 - J - 1).
    """
    if abs(2*J - N) % 2 != 0
        return 0
    end
    k = Int(N/2 - J)
    function C(n, r)
        if r < 0 || r > n
            return 0
        end
        return binomial(n, r)
    end
    return C(N, k) - C(N, k-1)
end

function build_spin_half_nodes(Nmax=6)
    nodes = []
    for N in 1:Nmax
        J_vals = [N/2 - k for k in 0:N]
        J_vals = [J for J in J_vals if J >= (N%2==0 ? 0 : 0.5) && abs(2*J - N) % 2 == 0]
        for J in J_vals
            m = multiplicity_spin_half(N, J)
            if m > 0
                push!(nodes, Dict("N" => N, "J" => J, "m" => m))
            end
        end
    end
    return nodes
end

function latex_frac_half(j)
    """Return LaTeX math string for J as a half-integer fraction."""
    k = Int(round(2*j))
    if k % 2 == 0   # integer
        return L"%$((k÷2))"
    else
        return L"\frac{%$k}{2}"
    end
end

# --------- Build data (Nmax=6) ---------
Nmax = 6
nodes = build_spin_half_nodes(Nmax)

# --------- Plot (monochrome, LaTeX tick labels for J) ---------
outfile_eps = "bratteli.pdf"

# Build lookup
node_set = Dict((d["N"], d["J"]) => d["m"] for d in nodes)

plot(framestyle=:box, aspect_ratio=:auto, size=(500, 350), dpi=300, # Reduced figure size
     grid = true, gridalpha = 0.7, gridcolor = "gray", gridlinewidth = 0.6, gridstyle = :dash)

# Edges: J' -> J with J = J' ± 1/2
for (N, J) in keys(node_set)
    if N > 1
        for dJ in (-0.5, 0.5)
            prev = (N-1, J - dJ)
            if haskey(node_set, prev)
                plot!([N-1, N], [J - dJ, J], color="gray", linewidth=0.8, legend=false)
            end
        end
    end
end

# Nodes
xs = [d["N"] for d in nodes]
ys = [d["J"] for d in nodes]
scatter!(xs, ys, markersize=12, markercolor="white", markerstrokecolor="black", # Increased marker size
         markerstrokewidth=0.8, marker=:circle, legend=false)

# Multiplicity labels near nodes (as math text)
for d in nodes
    annotate!(d["N"], d["J"], "$(d["m"])")
end

# Axes/ticks with LaTeX-ish labels
xlabel!("同一半スピンの数")
ylabel!("全スピン")

xticks!(sort(collect(Set(xs))))
ylims!(-0.2, 3.3) # Set y-axis limit up to 3
y_tick_vals = collect(0:0.5:3.0) # Set y-ticks up to 3
yticks!(y_tick_vals, [latex_frac_half(v) for v in y_tick_vals])

savefig(outfile_eps)
current()
