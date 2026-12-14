using Test
using CairoMakie
using HeatPlate
using LinearAlgebra
import Ferrite as FE

const HP = HeatPlate

function poisson_error(n)
    p = Plate(; nx=n, ny=n, width=1.0)
    exact(x,y) = sinpi(x)*sinpi(y)
    f = HP.assemble_load(p, (x,y) -> 2π^2*exact(x,y))
    K = copy(p.K)
    FE.apply!(K, f, p.cold)
    p.u .= K \ f
    maximum(abs(approx - exact(node.x...)) for (approx,node) in zip(temperature(p), p.grid.nodes))
end

function click_plate!(fig, ax, x, y)
    scene = ax.scene
    pixel = Makie.project(scene, Point2f(x,y)) + Makie.viewport(scene)[].origin
    events(fig).mouseposition[] = Tuple(pixel)
    for action in (Mouse.press, Mouse.release)
        events(fig).mousebutton[] = Makie.MouseButtonEvent(Mouse.left, action)
    end
end

@testset "HeatPlate" begin
    @testset "Manufactured steady solution" begin
        coarse, fine = poisson_error(8), poisson_error(16)
        @info "Maximum nodal errors on 8 × 8 and 16 × 16 meshes" coarse fine ratio=coarse/fine
        @test 3 < coarse/fine < 5
    end

    @testset "Insulation and heater loads" begin
        for shape in (:plate, :lshape, :hole)
            p = Plate(; nx=16, ny=8, shape, edges=:insulated)
            temperature(p) .= [1 + cospi(n.x[1])*sinpi(n.x[2]) for n in p.grid.nodes]
            initial = total_heat(p)
            @test initial ≈ sum(p.M*p.u)
            step!(p, 200)
            @test total_heat(p) ≈ initial rtol=1e-10
            @test maximum(p.u) - minimum(p.u) < 1
            factor = p.factor
            @test add_heater!(p, 0.5, 0.5; power=2)
            @test add_heater!(p, 0.7, 0.25; power=0.5)
            @test p.load ≈ 2*p.heaters[1].load + 0.5*p.heaters[2].load
            step!(p, 5)
            @test total_heat(p) ≈ initial + 5*p.dt*sum(p.load)
            remove_heater!(p, 1)
            @test p.load == 0.5*p.heaters[1].load
            clear!(p)
            @test iszero(p.load) && isempty(p.heaters)
            @test p.factor === factor
        end
    end

    @testset "Steady cold plate and symmetry" begin
        p = Plate()
        @test length(temperature(p)) == 861
        @test length(p.grid.cells) == 800
        add_heater!(p, 1.0, 0.5)
        step!(p)
        first_step = maximum(p.u)
        step!(p, 180)
        previous = copy(p.u)
        step!(p)
        @test 0 < first_step < maximum(p.u)
        @test norm(p.u - previous, Inf) < 1e-10
        field = reshape(temperature(p), 41, 21)
        @test field ≈ reverse(field; dims=1) atol=1e-12
        @test field ≈ reverse(field; dims=2) atol=1e-12
        @test iszero(field[[1,end],:]) && iszero(field[:,[1,end]])
        @test !add_heater!(p, -0.1, 0.5)
        @test all(add_heater!(p, i/10, 0.4) for i in 1:7)
        @test !add_heater!(p, 1.6, 0.5)
    end

    @testset "Cut cells and boundaries" begin
        for (shape, nodes, cells) in ((:plate,45,32), (:lshape,37,24), (:hole,44,28))
            p = Plate(; nx=8, ny=4, shape)
            @test length(p.grid.nodes) == nodes
            @test length(p.grid.cells) == cells
            @test sort(p.node_dofs) == collect(1:nodes)
            @test sum(p.M) ≈ cells/16
            @test norm(p.K*ones(nodes), Inf) < 1e-12
            add_heater!(p, 0.5, 0.5)
            step!(p, 50)
            outer = [n.x[1] ≈ 0 || n.x[1] ≈ 2 || n.x[2] ≈ 0 || n.x[2] ≈ 1 for n in p.grid.nodes]
            @test iszero(temperature(p)[outer])
            @test minimum(temperature(p)[.!outer]) > 0
            shape == :hole && @test !add_heater!(p, 1, 0.5)
            shape == :lshape && @test !add_heater!(p, 1.5, 0.75)
        end
    end

    @testset "Explorer" begin
        CairoMakie.activate!(; px_per_unit=1)
        fig, s = build_explorer(; size=(960,576))
        Makie.update_state_before_display!(fig)
        c = s.controls
        @test fig isa Figure
        click_plate!(fig, s.ax, 0.45, 0.5)
        @test length(s.plate[].heaters) == length(s.markers[]) == 1
        click_plate!(fig, s.ax, 0.46, 0.49)
        @test isempty(s.plate[].heaters) && isempty(s.markers[])
        set_close_to!(c.power, 1.75)
        click_plate!(fig, s.ax, 0.5, 0.5)
        @test only(s.plate[].heaters).power == 1.75
        HP.advance!(s)
        @test total_heat(s.plate[]) > 0
        @test occursin("861 nodes · 800 elements", s.status[])
        c.edges.active[] = true
        @test s.plate[].edges == :insulated
        factor, mass, warm = s.plate[].factor, s.plate[].M, copy(s.plate[].u)
        set_close_to!(c.conductivity, 2.0)
        @test s.plate[].k == 2.0 && s.plate[].factor !== factor
        @test s.plate[].M === mass && s.plate[].u == warm
        c.edges.active[] = false
        @test s.plate[].edges == :cold
        set_close_to!(c.detail, 16)
        old = copy(temperature(s.plate[]))
        set_close_to!(c.detail, 32)
        @test reshape(temperature(s.plate[]),33,17)[1:2:end,1:2:end] ≈ reshape(old,17,9)
        @test length(s.plate[].heaters) == 1
        @test size(s.plate[].cell_ids) == (32,16)
        for shape in (:lshape, :hole, :plate)
            c.buttons[shape].clicks[] += 1
            @test s.plate[].shape == shape
            if shape == :hole
                click_plate!(fig, s.ax, 1, 0.5)
                @test length(s.markers[]) == 1
            end
        end
        c.mesh.active[] = false
        @test !s.overlay.visible[]
        c.mesh.active[] = true
        @test s.overlay.visible[]
        HP.advance!(s)
        @test occursin("step ", s.status[])
        mktempdir() do dir
            path = joinpath(dir, "plate.png")
            save(path, fig; px_per_unit=1)
            @test filesize(path) > 1024
        end
        c.clear.clicks[] += 1
        @test isempty(s.markers[]) && iszero(s.plate[].load)
        @test total_heat(s.plate[]) > 0
    end
end
