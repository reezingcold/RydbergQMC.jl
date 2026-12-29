using Printf: @sprintf

"""Write the two panels for the seven-site observations example to an SVG file."""
function save_observation_plot(result, path)
    thermal, projector, C = result.thermal.data, result.run.stats, result.C
    size(C) == (7, 7) || throw(DimensionMismatch("expected a seven-site chain"))
    curves = ((thermal, "#006e75", "Thermal (β = 2)", 70),
              (projector, "#b64a19", "Projector (M = 256)", 266))
    # Both panels occupy the vertical interval 110:530. Sites run from 1 to 7.
    x = i -> 114 + 78 * (i - 1)
    ymax = maximum(maximum(t.mean.n_i .+ t.stderr.n_i) for (t, _, _, _) in curves) <= 0.8 ? 0.8 : 1.0
    y = v -> round(530 - 420 * v / ymax; digits=2)

    mkpath(dirname(abspath(path)))
    open(path, "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" width="1260" height="618" viewBox="0 0 1260 618">
        <title>Local excitation density and connected correlations in a seven-site Rydberg chain</title>
        <desc>Error bars show one standard error from block means. The matrix shows connected occupations at the projector midpoint.</desc>
        <defs>
          <linearGradient id="covariance" x1="0%" y1="0%" x2="0%" y2="100%">
            <stop offset="0%" stop-color="#aa3614"/><stop offset="50%" stop-color="#fff"/>
            <stop offset="100%" stop-color="#175494"/>
          </linearGradient>
        </defs>
        <rect width="1260" height="618" fill="white"/>
        <g font-family="Helvetica, Arial, sans-serif" font-size="17" fill="#192d3e">
        <g font-size="24" font-weight="bold">
          <text x="54" y="43">(a)  Local excitation density</text>
          <text x="682" y="43">(b)  Connected correlations</text>
        </g>
        <g fill="#455b6e">
          <text x="606" y="80" text-anchor="end">±1 block SE</text>
          <text x="720" y="80">Projector midpoint    ·    C(i, j) = ⟨n(i)n(j)⟩ − ⟨n(i)⟩⟨n(j)⟩</text>
        </g>
        <g text-anchor="middle">
          <text transform="translate(30 320) rotate(-90)" font-size="20">⟨n(i)⟩</text>
          <text x="348" y="594" font-size="19">Site i</text>
          <text transform="translate(663 320) rotate(-90)" font-size="19">Site i</text>
          <text x="930" y="594" font-size="19">Site j</text>""")
        for tick in 0.0:0.2:ymax
            println(io, """<path d="M90 $(y(tick))H606" stroke="#d7e1e9"/>
            <text x="76" y="$(y(tick)+6)" text-anchor="end">$(@sprintf("%.1f", tick))</text>""")
        end
        println(io, """<path d="M90 110V530H606" fill="none" stroke="#60768a" stroke-width="1.5"/>""")
        for i in 1:7
            println(io, """<text x="$(x(i))" y="557">$i</text>
            <text x="$(690+60i)" y="557">$i</text>
            <text x="699" y="$(86+60i)">$i</text>""")
        end

        # Use the same symbols in the legend and the plot. Each cap spans 12 px.
        for (k, (t, color, label, left)) in enumerate(curves)
            points = join(("$(x(i)),$(y(t.mean.n_i[i]))" for i in 1:7), " ")
            marker = (u, v) -> k == 1 ?
                """<circle cx="$u" cy="$v" r="5"/>""" :
                """<rect x="$(u-4.5)" y="$(v-4.5)" width="9" height="9"/>"""
            println(io, """<text x="$(left+46)" y="80" text-anchor="start">$label</text>
            <g stroke="$color" fill="$color" stroke-width="2.5">
            <path d="M$left 74h36"/>$(marker(left+18, 74))
            <polyline points="$points" fill="none" stroke-linejoin="round"/>""")
            for i in 1:7
                m, se = t.mean.n_i[i], t.stderr.n_i[i]
                u, hi, lo = x(i), y(m+se), y(m-se)
                println(io, """<path d="M$u $hi V$lo M$(u-6) $hi h12 M$(u-6) $lo h12" stroke-width="2"/>
                <g stroke="white" stroke-width="1.2">$(marker(u,y(m)))</g>""")
            end
            println(io, "</g>")
        end

        # Binary occupations bound |Cᵢⱼ| by 1/4. Use the same scale for both signs.
        for i in 1:7, j in 1:7
            u, v, c = 720 + 60*(j-1), 110 + 60*(i-1), C[i, j]
            color = c < 0 ? "#175494" : "#aa3614"
            ink = abs(c) > 0.163 ? "#fff" : "#192d3e"
            println(io, """<rect x="$u" y="$v" width="60" height="60" fill="$color" fill-opacity="$(round(4 * abs(c); digits=4))" stroke="#e1e7eb"/>
            <text x="$(u+30)" y="$(v+35)" fill="$ink" font-size="15">$(@sprintf("%.4f", c))</text>""")
        end
        println(io, """<rect x="1162" y="110" width="16" height="420" fill="url(#covariance)" stroke="#d7e1e9"/>""")
        for c in (0.25, 0.10, 0.0, -0.10, -0.25)
            v = 320 - 840c
            println(io, """<path d="M1178 $v h5" stroke="#60768a"/>
            <text x="1190" y="$(v+6)" text-anchor="start">$(@sprintf("%.2f", c))</text>""")
        end
        println(io, "</g></g></svg>")
    end
    return path
end
