#!/usr/bin/env julia

using StatsPlots
using LaTeXStrings

# q の範囲
q = range(-4, 4, length=400)

# 3 つの関数
f1(q) = 1.0
f2(q) = 1 .- exp.(-q.^2) .+ (1/20) .* q.^2
f3(q) = q ./ (1 .+ exp.(-q))

default(fmt = :pdf)

plt = plot(
    q, f1.(q);
    xlabel = L"q",
    ylabel = L"\phi(q)",
    ylims = (-0.5, 4.5),
    legend = :topleft,
    linecolor = :black,
    linestyle = :dash,
    linewidth = 2,
    label = L"1",
)

plot!(
    plt,
    q, f2.(q);
    linecolor = :black,
    linestyle = :solid,
    linewidth = 2,
    label = L"1 - \exp(-q^2) + \frac{1}{20} q^2",
)

plot!(
    plt,
    q, f3.(q);
    linecolor = :black,
    linestyle = :dot,
    linewidth = 2,
    label = L"\dfrac{q}{1 + \exp(-q)}",
)

savefig(plt, "phi_functions.pdf")
