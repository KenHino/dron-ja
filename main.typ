#import "@preview/roremu:0.1.0": roremu
#import "template.typ": *
#import "macro.typ": substack


#show: layout.with(
  title: [テンソルネットワーク#linebreak() で紐解く量子多体化学],
  subtitle: [],
  // author: [京都大学理学研究科化学専攻 博士後期課程 #linebreak() 樋󠄀野 健太郎],
  author: [樋󠄀野 健太郎],
  publisher: [],
  fonts: (
    // In macOS, use Hiragino
    sans-serif: ("Hiragino Kaku Gothic ProN"),
    serif: ("Hiragino Mincho ProN"),
    mono: ("UDEV Gothic 35"),
    // In windows, use UD
    // sans-serif: ("BIZ UDGothic"),
    // serif: ("BIZ UDGothic"),
    // mono: ("BIZ UDGothic"),
  ),
)


= まえがき

#include "introduction.typ"

#show: document
#set heading(numbering: "1.")
#show heading.where(level: 1): it => {
  counter(math.equation).update(0)
  it
}
#set math.equation(
  numbering: (..nums) => {
    let ch = counter(heading.where(level: 1)).at(here()).first()
    numbering("(1.1)", ch, ..nums)
  }
)


#include "manybody.typ"
#include "electron.typ"
#include "boson.typ"
#include "spin.typ"
#include "model.typ"
#include "domain.typ"
#include "liouville.typ"
#include "krylov.typ"

#include "tn.typ"
#include "tensor-train.typ"
#include "mps.typ"
#include "mpo.typ"
#include "mpdo.typ"
#include "dmrg.typ"
#include "tdvp.typ"
// #include "software.typ"

= 量子多体化学への応用 <chp:application>

#text([章@chp:manybody])で興味ある化学の量子多体問題, #text([章@chp:tn])でテンソルネットワークを道具として用いる方法を紹介しました。大抵のテンソルネットワークを用いた化学系の量子多体計算はすでに理解するための事前知識が得られたと思います。本章では最後に応用例をいくつか紹介します。

// == 電子状態計算
// 
// 電子状態計算は著者の専門ではないので簡単な計算例を示します。
// - テトラセン
// - ルブレンの計算

== 原子核波束
#include "local-anharm.typ"
#include "gridpes.typ"
#include "nnmpo.typ"
== 開放量子系
#include "openquantum.typ"
== 電子スピン緩和 <sec:radical-pair>
#include "radicalpair.typ"

// #show: appendix
// #include "appendices.typ"

#set text(lang: "en")
#bibliography("phd-thesis.bib", style: "american-physics-society", title: "参考文献")

// 最後に空白ページを2枚追加 (製本入稿)
// ここから先（＝最後の空白ページ）だけ無印にする
#set page(
  header: none,
  footer: none,
  numbering: none,
)

// 空白ページ1
#pagebreak()

// 空白ページ2
#pagebreak()
