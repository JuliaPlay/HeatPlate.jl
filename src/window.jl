const TEMPERATURE_RANGE = (0.0, 0.6)

function plate_geometry(p)
    points = [Point2f(node.x...) for node in p.grid.nodes]
    faces = Makie.GeometryBasics.GLTriangleFace[]
    counts = Dict{Tuple{Int,Int},Int}()
    for cell in p.grid.cells
        a,b,c,d = cell.nodes
        push!(faces, (a,b,c), (a,c,d))
        for side in ((a,b), (b,c), (c,d), (d,a))
            key = minmax(side...)
            counts[key] = get(counts, key, 0) + 1
        end
    end
    grid, rim = Point2f[], Point2f[]
    for ((a,b), count) in counts
        push!(grid, points[a], points[b])
        count == 1 && push!(rim, points[a], points[b])
    end
    (; surface=Makie.GeometryBasics.Mesh(points, faces), grid, rim)
end

function panel_slider(panel, row, title, values, initial, format)
    labels = GridLayout(panel[row,1])
    colsize!(labels, 1, Auto(false))
    Label(labels[1,1], title; halign=:left, fontsize=15)
    slider = Slider(panel[row+1,1]; range=values, startvalue=initial)
    Label(labels[1,2], lift(format, slider.value); color=PLAY.muted, fontsize=14, halign=:right)
    slider
end

function panel_toggle(panel, row, label; active=false)
    line = GridLayout(panel[row,1])
    colsize!(line, 1, Auto(false))
    toggle = Toggle(line[1,2]; active, length=36, markersize=19,
                    framecolor_active=Makie.to_color(PLAY.amber), framecolor_inactive=Makie.to_color(PLAY.grid))
    Label(line[1,1], lift(label, toggle.active); halign=:left, fontsize=15)
    toggle
end

function plate_controls(panel, selected, nx, compact)
    colsize!(panel, 1, Relative(1))
    play_section!(panel, 1, "Shape")
    shapes = GridLayout(panel[2,1])
    colgap!(shapes, 5)
    buttons = Dict(key => Button(shapes[1,i]; label, fontsize=14, padding=(4,4,5,5),
        width=Relative(1), buttoncolor=lift(s -> s == key ? PLAY.amber : PLAY.grid, selected),
        labelcolor=lift(s -> s == key ? PLAY.bg : PLAY.text, selected))
        for (i,(key,label)) in enumerate(((:plate,"Plate"), (:lshape,"L-shape"), (:hole,"Hole"))))
    play_section!(panel, 3, "Heat")
    power = panel_slider(panel, 4, "Heater power", 0.25:0.25:3, 1.0, string)
    conductivities = round.(2.0 .^ (-2:0.125:2); digits=3)
    conductivity = panel_slider(panel, 6, "Conductivity", conductivities, 1.0, x -> "$(x)×")
    edges = panel_toggle(panel, 8, b -> b ? "Edges · insulated" : "Edges · cold")
    clear = Button(panel[9,1]; label="Clear heaters", width=Relative(1), fontsize=14, padding=(4,4,4,4))
    play_section!(panel, 10, "Mesh")
    detail = panel_slider(panel, 11, "Mesh detail", 8:8:96, nx, n -> "$n × $(n÷2)")
    mesh = panel_toggle(panel, 13, _ -> "Show mesh"; active=true)
    Label(panel[14,1], "Each corner holds a temperature. Heat flows between neighbours.";
          fontsize=14, color=PLAY.muted, halign=:left, justification=:left, word_wrap=true, tellwidth=false)
    rowgap!(panel, compact ? 5 : 9)
    for row in (2, 9, 13)
        rowgap!(panel, row, compact ? 12 : 18)
    end
    (; buttons, power, conductivity, edges, clear, detail, mesh)
end

function refresh_heaters!(s)
    s.markers[] = Point2f[Point2f(h.x,h.y) for h in s.plate[].heaters]
end

function refresh_status!(s)
    p = s.plate[]
    timing = isnothing(s.step_ms[]) ? "ready" : "step $(round(s.step_ms[]; digits=2)) ms"
    s.status[] = "$(length(p.u)) nodes · $(length(p.grid.cells)) elements · $timing · total heat $(round(total_heat(p); digits=3))"
end

function change_mesh!(s, shape, nx)
    p = remesh(s.plate[], nx, nx÷2, shape)
    geo = plate_geometry(p)
    s.plate[] = p
    s.selected[] = shape
    Makie.update!(s.surface; arg1=geo.surface, color=Float32.(temperature(p)))
    s.grid[] = geo.grid
    s.rim[] = geo.rim
    s.cursor[] = Point2f[]
    s.step_ms[] = nothing
    refresh_heaters!(s)
    refresh_status!(s)
end

function place!(s, x, y)
    p = s.plate[]
    first(locate(p,x,y)) == 0 && return
    i = findfirst(h -> hypot(x-h.x,y-h.y) <= HEATER_RADIUS, p.heaters)
    if isnothing(i)
        add_heater!(p, x, y; power=s.controls.power.value[])
    else
        remove_heater!(p, i)
    end
    refresh_heaters!(s)
end

function wire_controls!(s)
    c = s.controls
    for (shape, button) in c.buttons
        on(button.clicks) do _
            shape == s.selected[] || change_mesh!(s, shape, c.detail.value[])
        end
    end
    on(c.detail.value) do nx
        change_mesh!(s, s.selected[], nx)
    end
    onany(c.conductivity.value, c.edges.active) do k, insulated
        p = s.plate[]
        set_material!(p, k, insulated ? :insulated : :cold)
        s.surface.color = Float32.(temperature(p))
        s.step_ms[] = nothing
        refresh_status!(s)
    end
    on(c.clear.clicks) do _
        clear!(s.plate[])
        refresh_heaters!(s)
    end
    on(events(s.ax).mousebutton; priority=2) do event
        if event.button == Mouse.left && event.action == Mouse.press && is_mouseinside(s.ax.scene)
            place!(s, mouseposition(s.ax.scene)...)
            return Consume(true)
        end
        Consume(false)
    end
    on(events(s.ax).mouseposition; priority=2) do _
        x, y = mouseposition(s.ax.scene)
        inside = is_mouseinside(s.ax.scene) && first(locate(s.plate[],x,y)) > 0
        s.cursor[] = inside ? [Point2f(x,y)] : Point2f[]
        Consume(false)
    end
end

"""
    build_explorer(; nx=40, size=(1200,720), dt=0.01)

Build the window without displaying it. Return `(; fig, state)`. Mesh widths
range from 8 to 96 in steps of 8. Call `HeatPlate.advance!(state)` to draw one step.
"""
function build_explorer(; nx=40, size=(1200,720), dt=0.01)
    nx in 8:8:96 || throw(ArgumentError("choose a mesh width from 8:8:96"))
    with_theme(juliaplay_theme(accent=PLAY.amber)) do
        fig, ax, panel, status = play_figure("HeatPlate",
            "Click to place a heater. Click its red ring to lift it off."; accent=PLAY.amber, size)
        colsize!(fig.layout, 2, Fixed(round(Int, size[1]*0.265)))
        view = GridLayout(fig[2,1])
        view[1,1] = ax
        colgap!(view, 10)
        limits!(ax, -0.035, 2.035, -0.035, 1.035)
        for action in (:rectanglezoom, :scrollzoom, :dragpan, :limitreset)
            deregister_interaction!(ax, action)
        end
        p = Plate(; nx, ny=nx÷2, dt)
        selected = Observable(:plate)
        controls = plate_controls(panel, selected, nx, size[2] <= 620)
        geo = plate_geometry(p)
        surface = mesh!(ax, geo.surface; color=Float32.(temperature(p)), shading=NoShading,
                        colormap=play_colormap(PLAY.amber), colorrange=TEMPERATURE_RANGE)
        Colorbar(view[1,2], surface; label="Temperature", width=9, height=Relative(0.60),
                 ticks=0:0.2:0.6, ticklabelsize=12, labelsize=13)
        grid, rim = Observable(geo.grid), Observable(geo.rim)
        overlay = linesegments!(ax, grid; visible=controls.mesh.active, linewidth=0.65, color=(PLAY.light,0.23))
        translate!(overlay, 0, 0, 1)
        translate!(linesegments!(ax, rim; linewidth=1, color=(PLAY.light,0.55)), 0, 0, 2)
        markers, cursor = Observable(Point2f[]), Observable(Point2f[])
        for (diameter, alpha) in ((31,0.10), (23,0.18))
            translate!(scatter!(ax, markers; markersize=diameter, color=(PLAY.red,alpha)), 0, 0, 3)
        end
        translate!(scatter!(ax, markers; markersize=13, color=:transparent,
                            strokecolor=PLAY.red, strokewidth=2.5), 0, 0, 4)
        translate!(scatter!(ax, cursor; markersize=21, color=:transparent,
                            strokecolor=PLAY.red, strokewidth=1.2), 0, 0, 5)
        state = (; plate=Ref(p), ax, controls, selected, status, surface, overlay, grid, rim, markers, cursor,
                 step_ms=Ref{Union{Float64,Nothing}}(nothing))
        wire_controls!(state)
        refresh_status!(state)
        (; fig, state)
    end
end

"""Advance a window by one time step and refresh its temperature field and status."""
function advance!(s)
    p = s.plate[]
    elapsed = @elapsed step!(p)
    s.step_ms[] = elapsed*1000
    s.surface.color = Float32.(temperature(p))
    refresh_status!(s)
end

"""Open the interactive heat plate and advance it until the window closes."""
function explore()
    fig, state = build_explorer()
    display(fig)
    while events(fig).window_open[]
        advance!(state)
        sleep(1/30)
    end
    nothing
end

"""Record three heaters warming a coarse plate that refines during the six-second clip."""
function demo(path="demo.gif")
    fig, s = build_explorer(; nx=16, size=(960,576), dt=0.002)
    place!(s, 0.54, 0.46)
    mkpath(dirname(abspath(path)))
    mktempdir() do dir
        clip = joinpath(dir, "plate.mkv")
        record(fig, clip, 1:120; framerate=20, px_per_unit=1) do frame
            frame == 32 && place!(s, 1.35, 0.68)
            frame == 62 && place!(s, 1.15, 0.28)
            frame == 92 && set_close_to!(s.controls.detail, 48)
            advance!(s)
        end
        palette = "split[a][b];[a]palettegen=max_colors=112[p];[b][p]paletteuse=dither=none"
        run(`$(ffmpeg()) -loglevel error -y -i $clip -filter_complex $palette -loop 0 $path`)
    end
    path
end
