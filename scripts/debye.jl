using Plots
using LaTeXStrings
using Measures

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

#gr()  # バックエンドをGRに固定（PyPlotを使わない場合）
pyplot()  # PyPlotバックエンドを使用する場合

# 既定フォントを丸ごと切替（全プロットに効く）
default(
  fontfamily = JP_SANS,
  titlefont  = font(JP_SERIF),
  guidefont  = font(JP_SERIF),
  tickfont   = font(JP_SANS),
  legendfont = font(JP_SANS),
)



#-----------------------------------------
# パラメータと関数
#-----------------------------------------
λ   = 1.0
ξc  = 1.0
ξmin, ξmax = 0.0, 5.0

Jdebye(ξ) = 2λ*ξ*ξc / (ξc^2 + ξ^2)

ξs = range(ξmin, ξmax; length=800)

# 離散化 10 点
N   = 10
ξis = range(0.3, 4.7; length=N)
Jis = Jdebye.(ξis)

# ガウス包絡（以前よりかなり狭く）
σ = (ξmax - ξmin) / (N * 8)   # ← ここを小さくするほどシャープ

Jdisc = zeros(length(ξs))
for (ξi, Ji) in zip(ξis, Jis)
    Jdisc .+= Ji .* exp.(-(ξs .- ξi).^2 ./ (2σ^2))
end

ymax = 1.02 * maximum(Jdebye.(ξs))
ymin = 0.0

#-----------------------------------------
# 左：連続デバイスペクトル密度
#-----------------------------------------
p1 = plot(
    ξs, Jdebye.(ξs),
    color = :black, lw = 3,
    xlabel = L"\xi\ \mathrm{(energy)}",         # 5) ξ(エネルギー) を強調
    ylabel = L"\tilde{J}_\mathrm{Debye}(\xi)",
    legend = false,
    xlims = (ξmin, ξmax),
    ylims = (ymin, ymax),
    xticks = false, yticks = false,            # 6) 目盛り数字なし
    grid = false,
    framestyle = :box,
)

# タイトル（日本語） 2)
annotate!(p1, (2.5, ymax + 0.1,
               text("Continuous Debys spectral density", 10, :center)))

# J_Debye の式 4)
annotate!(p1, (3.5, ymax*0.80,
    text(L"\tilde{J}_\mathrm{Debye}(\xi)=\dfrac{2\lambda\,\xi\,\xi_c}{\xi_c^{2}+\xi^{2}}",
         10, :center)))

#-----------------------------------------
# 右：離散化スペクトル密度
#-----------------------------------------
p2 = plot(
    ξs, Jdisc,
    color = :black, lw = 3,
    xlabel = L"\xi\ \mathrm{(energy)}",
    ylabel = L"\tilde{J}(\xi)",
    legend = false,
    xlims = (ξmin, ξmax),
    ylims = (ymin, ymax),
    xticks = false, yticks = false,
    grid = false,
    framestyle = :box,
)

# タイトル（日本語） 2)
annotate!(p2, (2.5, ymax + 0.1,
               text("Discrete spectral density", 10, :center)))

# 離散点の位置を縦の点線で表示
for (ξi, Ji) in zip(ξis, Jis)
    plot!(p2, [ξi, ξi], [0, Ji],
          color = :black, lw = 1, ls = :dot, label = "")
end

#-----------------------------------------
# 並べて表示 & 保存
# bottom / top のマージンを広めに 1)
#-----------------------------------------
plt = plot(p1, p2,
           layout = (1, 2),
           size = (900, 350),
           bottom_margin = 5mm,
           top_margin    = 10mm,
           left_margin   = 8mm,
           right_margin  = 8mm)

savefig(plt, "debye_discretised.pdf")
display(plt)
