const PLAY = (
    bg = "#10131a",
    panel = "#171b24",
    grid = "#262b38",
    text = "#e8eaf0",
    muted = "#8b93a7",
    light = "#f4f1ea",
    blue = "#6682df",
    green = "#60ad51",
    purple = "#aa79c1",
    red = "#d5635c",
    amber = "#e5a24a",
)

"""
    juliaplay_theme(; accent = PLAY.blue)

The shared JuliaPlay look: dark background, Julia's four logo colours, `accent` on the controls.
"""
function juliaplay_theme(; accent = PLAY.blue)
    Theme(
        backgroundcolor = PLAY.bg,
        textcolor = PLAY.text,
        fontsize = 16,
        palette = (color = [PLAY.blue, PLAY.green, PLAY.purple, PLAY.red],),
        Axis = (
            backgroundcolor = PLAY.panel,
            xgridcolor = PLAY.grid,
            ygridcolor = PLAY.grid,
            leftspinevisible = false,
            rightspinevisible = false,
            topspinevisible = false,
            bottomspinevisible = false,
            xtickcolor = PLAY.muted,
            ytickcolor = PLAY.muted,
            xticklabelcolor = PLAY.muted,
            yticklabelcolor = PLAY.muted,
            xlabelcolor = PLAY.muted,
            ylabelcolor = PLAY.muted,
            titlealign = :left,
            titlecolor = PLAY.text,
            subtitlecolor = PLAY.muted,
        ),
        Slider = (
            color_active = accent,
            color_active_dimmed = (accent, 0.6),
            color_inactive = PLAY.grid,
        ),
        Button = (
            buttoncolor = PLAY.grid,
            buttoncolor_hover = (accent, 0.45),
            buttoncolor_active = accent,
            labelcolor = PLAY.text,
            labelcolor_hover = PLAY.text,
            labelcolor_active = PLAY.bg,
            cornerradius = 6,
        ),
        Toggle = (
            framecolor_active = accent,
            framecolor_inactive = PLAY.grid,
            buttoncolor = PLAY.light,
        ),
        Label = (color = PLAY.text,),
        Legend = (backgroundcolor = PLAY.panel, framevisible = false, labelcolor = PLAY.text),
        Colorbar = (ticklabelcolor = PLAY.muted, tickcolor = PLAY.muted, labelcolor = PLAY.muted, spinewidth = 0),
    )
end

"""
    play_colormap(accent)

Sequential map from the background through `accent` to off-white, for scalar fields.
"""
play_colormap(accent) = cgrad([PLAY.bg, accent, PLAY.light])

"""
    play_diverging()

Julia blue through the background to Julia red, for signed fields.
"""
play_diverging() = cgrad([PLAY.blue, PLAY.bg, PLAY.red])

"""
    play_figure(title, subtitle; accent = PLAY.blue, size = (1200, 720), aspect = DataAspect())

The shared JuliaPlay window: a header, the simulation on the left, a control panel on the right,
and a status line. Returns `(; fig, ax, panel, status)`; set `status[]` to update the status line.
"""
function play_figure(title, subtitle; accent = PLAY.blue, size = (1200, 720), aspect = DataAspect())
    fig = Figure(; size, backgroundcolor = PLAY.bg)
    header = fig[1, 1:2] = GridLayout(; tellwidth = false)
    Label(header[1, 1], title; fontsize = 30, font = :bold, color = PLAY.text, halign = :left, tellwidth = false)
    Label(header[2, 1], subtitle; fontsize = 16, color = PLAY.muted, halign = :left, tellwidth = false)
    ax = Axis(fig[2, 1]; aspect)
    hidedecorations!(ax)
    panel = fig[2, 2] = GridLayout(; valign = :top, tellheight = false)
    colsize!(fig.layout, 2, Fixed(300))
    status = Observable("")
    Label(fig[3, 1], status; color = accent, fontsize = 14, halign = :left, tellwidth = false)
    Label(fig[3, 2], "JuliaPlay"; color = PLAY.muted, fontsize = 14, halign = :right, tellwidth = false)
    return (; fig, ax, panel, status)
end

"""
    play_section!(panel, row, text)

A small muted heading in the control panel.
"""
play_section!(panel, row, text) =
    Label(panel[row, 1], uppercase(text); fontsize = 12, color = PLAY.muted, halign = :left, tellwidth = false)
