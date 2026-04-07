using LinearAlgebra
using Images
using FileIO
using LaTeXStrings
using Plots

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

# パラメータ
n = 100                       # pixel size: 100 x 100
xs = range(-1.0, 1.0, length=n)
ys = range(-1.0, 1.0, length=n)

# 元画像: f(x,y) = exp(-(4x^2 + 2xy + y^2))
# 対角化して回転座標(u,v)にし、2次形式を対角化して分離可能にする
M = [4.0 1.0; 1.0 1.0]            # 4x^2 + 2xy + y^2 = [x y] * M * [x; y]
eig = eigen(M)
Λ = eig.values
Q = eig.vectors                  # M = Q * Diagonal(Λ) * Q'

function f(x, y, rotate=false)
    if rotate
        r = 20.0 * norm(
            [x y] * transpose(Q) * M * Q * [x; y]
        )
    else
        r = 20.0 * norm(
            [x y] * M * [x; y]
        )
    end
    # if x^2+y^2 > 1
    if r > 14
        return 0.0
    else
        return exp(-r*(sin(r)^2))
    end
end

# 元画像（回転なし）と回転あり版の両方を作る
A_no = [f(x, y, false) for y in ys, x in xs]   # 行= y, 列= x
A_rot = [f(x, y, true)  for y in ys, x in xs]

# 特異値分解（両方）
S_no = svd(Float64.(A_no)); U_no = S_no.U; s_no = S_no.S; V_no = S_no.V
S_rot = svd(Float64.(A_rot)); U_rot = S_rot.U; s_rot = S_rot.S; V_rot = S_rot.V

k = 10  # 上位k個の特異値を保持

Ak_no = U_no[:,1:k] * Diagonal(s_no[1:k]) * V_no[:,1:k]'
Ak_rot = U_rot[:,1:k] * Diagonal(s_rot[1:k]) * V_rot[:,1:k]'

# 値域を0..1にクリップ（表示・保存のため）
Ak_no_clipped = clamp.(Ak_no, 0.0, 1.0)
Ak_rot_clipped = clamp.(Ak_rot, 0.0, 1.0)

# プロット作成（上段: 回転無し、下段: 回転あり）
if en
title_no = "Original Image (No Rotation)"
title_rot = "Original Image (With Rotation)"
title_svd = "SVD Compression (r=$(k))"
xlabel = "Singular Value Index"
ylabel = "Cumulative Contribution Ratio"
else
title_no = "元画像（回転なし）"
title_rot = "元画像（回転あり）"
title_svd = "SVD圧縮（r=$(k)）"
xlabel = "特異値インデックス"
ylabel = "累積寄与率"
end
p1_no = heatmap(xs, ys, A_no, color = :grays, aspect_ratio = 1,
                title = title_no, framestyle = :none, colorbar=false)
p2_no = heatmap(xs, ys, Ak_no_clipped, color = :grays, aspect_ratio = 1,
                title = title_svd, framestyle = :none, colorbar=false)

sv2_no = s_no .^ 2
cum_no = cumsum(sv2_no) ./ sum(sv2_no)
inds_no = 1:length(s_no)
# 寄与率の図は少しだけ小さく、フォントも少し小さめに設定
p3_no = plot(inds_no, cum_no, lw=2,
             xlabel=xlabel, 
             ylabel=ylabel,
             legend=false,
             size=(300,300),
             color=:black)
vline!(p3_no, [k], lc=:gray, lw=2, linestyle=:dash)
vspan!(p3_no, max(1, k-3), min(length(s_no), k+3), color=:gray, alpha=0.08)
cumk_no = round(cum_no[k]*100; digits=2)
annotate!(p3_no, (k+2+20, clamp(cum_no[k], 0.05, 0.95), text("$cumk_no%", 0, :left, font(JP_SANS))))

# 下段（回転あり）
p1_rot = heatmap(xs, ys, A_rot, color = :grays, aspect_ratio = 1,
                 title = title_rot, framestyle = :none, colorbar=false)
p2_rot = heatmap(xs, ys, Ak_rot_clipped, color = :grays, aspect_ratio = 1,
                 title = title_svd, framestyle = :none, colorbar=false)

sv2_rot = s_rot .^ 2
cum_rot = cumsum(sv2_rot) ./ sum(sv2_rot)
inds_rot = 1:length(s_rot)
p3_rot = plot(inds_rot, cum_rot, lw=2,
              xlabel=xlabel, 
              ylabel=ylabel,
              legend=false,
              size=(300,300),
              color=:black)
vline!(p3_rot, [k], lc=:gray, lw=2, linestyle=:dash)
vspan!(p3_rot, max(1, k-3), min(length(s_rot), k+3), color=:gray, alpha=0.08)
cumk_rot = round(cum_rot[k]*100; digits=2)
annotate!(p3_rot, (k+2+20, clamp(cum_rot[k], 0.05, 0.95), text("$cumk_rot%", 0, :left, :center, font(JP_SANS))))

# 2x3 レイアウトで並べて保存
p = plot(p1_no, p2_no, p3_no, p1_rot, p2_rot, p3_rot, layout = (2,3), size = (1200, 900))
savefig(p, "svd_comparison.pdf")

# A を非回転版にして後続の統計表示と整合させる
A = A_no

# 圧縮情報を簡単に出力
orig_size = length(A)           # 総ピクセル数
stored_values = k*(1 + n + n)   # 理論的に保存する要素数(U[:,1:k], svals[1:k], V[:,1:k])
@info "original.png, compressed_k$(k).png, svd_comparison.png を保存しました"
@info "元行列サイズ: $(n)×$(n), ピクセル総数 = $orig_size"
@info "k = $k を使用; 保存要素数（概算） ≈ $stored_values"
