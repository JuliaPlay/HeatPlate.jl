const HEATER_RADIUS = 0.08
const MAX_HEATERS = 8

struct Heater
    x::Float64
    y::Float64
    power::Float64
    load::Vector{Float64}
end

"""
    Plate(; nx=40, ny=20, shape=:plate, k=1.0, dt=0.01, edges=:cold, width=2.0)

Build a cool, unit-height plate with bilinear quadrilateral elements. Choose
`:plate`, `:lshape` or `:hole`. The original rectangle's edges can be `:cold`
or `:insulated`. Cut edges always insulate. Heat capacity is one.
"""
mutable struct Plate{G,D,C,F}
    grid::G
    dh::D
    cold::C
    shape::Symbol
    width::Float64
    cell_ids::Matrix{Int}
    node_dofs::Vector{Int}
    M::SparseMatrixCSC{Float64,Int}
    K::SparseMatrixCSC{Float64,Int}
    weights::Vector{Float64}
    k::Float64
    dt::Float64
    edges::Symbol
    factor::F
    u::Vector{Float64}
    rhs::Vector{Float64}
    heaters::Vector{Heater}
    load::Vector{Float64}
end

function plate_grid(nx, ny, shape, width)
    base = FE.generate_grid(FE.Quadrilateral, (nx, ny), FE.Vec((0.0, 0.0)), FE.Vec((width, 1.0)))
    ids = zeros(Int, nx, ny)
    kept = FE.Quadrilateral[]
    used = falses(length(base.nodes))
    for j in 1:ny, i in 1:nx
        x, y = (i-0.5)/nx, (j-0.5)/ny
        shape == :lshape && x > 0.5 && y > 0.5 && continue
        shape == :hole && 0.375 < x < 0.625 && 0.25 < y < 0.75 && continue
        cell = base.cells[i + nx*(j-1)]
        push!(kept, cell)
        used[collect(cell.nodes)] .= true
        ids[i,j] = length(kept)
    end
    isempty(kept) && throw(ArgumentError("shape leaves no elements at this resolution"))
    renumber = cumsum(used)
    cells = [FE.Quadrilateral(map(n -> renumber[n], cell.nodes)) for cell in kept]
    FE.Grid(cells, base.nodes[used]), ids
end

function assemble_matrices(dh, ip)
    cv = FE.CellValues(FE.QuadratureRule{FE.RefQuadrilateral}(2), ip)
    M, K = FE.allocate_matrix(dh), FE.allocate_matrix(dh)
    mass, stiffness = FE.start_assemble(M), FE.start_assemble(K)
    Me, Ke = zeros(4,4), zeros(4,4)
    node_dofs = zeros(Int, FE.ndofs(dh))
    for cell in FE.CellIterator(dh)
        FE.reinit!(cv, cell)
        dofs = FE.celldofs(cell)
        node_dofs[FE.getnodes(cell)] .= dofs
        fill!(Me, 0)
        fill!(Ke, 0)
        for q in 1:FE.getnquadpoints(cv)
            w = FE.getdetJdV(cv, q)
            for j in 1:4, i in 1:4
                Me[i,j] += FE.shape_value(cv,q,i) * FE.shape_value(cv,q,j) * w
                Ke[i,j] += dot(FE.shape_gradient(cv,q,i), FE.shape_gradient(cv,q,j)) * w
            end
        end
        FE.assemble!(mass, dofs, Me)
        FE.assemble!(stiffness, dofs, Ke)
    end
    M, K, node_dofs
end

function step_factor(M, K, k, dt, edges, cold)
    edges in (:cold, :insulated) || throw(ArgumentError("unknown edge condition"))
    isfinite(k) && k > 0 && isfinite(dt) && dt > 0 || throw(ArgumentError("k and dt must be positive and finite"))
    A = M + (dt*k)*K
    edges == :cold && FE.apply!(A, cold)
    cholesky(Symmetric(A))
end

function Plate(; nx=40, ny=20, shape=:plate, k=1.0, dt=0.01, edges=:cold, width=2.0)
    nx > 0 && ny > 0 && isfinite(width) && width > 0 || throw(ArgumentError("invalid plate dimensions"))
    shape in (:plate, :lshape, :hole) || throw(ArgumentError("unknown plate shape"))
    grid, ids = plate_grid(nx, ny, shape, Float64(width))
    ip = FE.Lagrange{FE.RefQuadrilateral,1}()
    dh = FE.DofHandler(grid)
    FE.add!(dh, :u, ip)
    FE.close!(dh)
    FE.addnodeset!(grid, "rim", x -> x[1] ≈ 0 || x[1] ≈ width || x[2] ≈ 0 || x[2] ≈ 1)
    cold = FE.ConstraintHandler(dh)
    FE.add!(cold, FE.Dirichlet(:u, FE.getnodeset(grid, "rim"), x -> 0.0))
    FE.close!(cold)
    FE.update!(cold, 0.0)
    M, K, node_dofs = assemble_matrices(dh, ip)
    factor = step_factor(M, K, k, dt, edges, cold)
    n = FE.ndofs(dh)
    Plate(grid, dh, cold, shape, Float64(width), ids, node_dofs, M, K, M*ones(n),
          Float64(k), Float64(dt), edges, factor, zeros(n), zeros(n), Heater[], zeros(n))
end

function set_material!(p, k, edges)
    p.factor = step_factor(p.M, p.K, k, p.dt, edges, p.cold)
    p.k, p.edges = k, edges
    edges == :cold && FE.apply_zero!(p.u, p.cold)
    p
end

function assemble_load(p, source)
    cv = FE.CellValues(FE.QuadratureRule{FE.RefQuadrilateral}(4), FE.Lagrange{FE.RefQuadrilateral,1}())
    f = zeros(length(p.u))
    for cell in FE.CellIterator(p.dh)
        FE.reinit!(cv, cell)
        for q in 1:FE.getnquadpoints(cv)
            x = FE.spatial_coordinate(cv, q, FE.getcoordinates(cell))
            w = source(x...) * FE.getdetJdV(cv, q)
            for (i, d) in enumerate(FE.celldofs(cell))
                f[d] += FE.shape_value(cv,q,i) * w
            end
        end
    end
    f
end

function locate(p, x, y)
    0 <= x <= p.width && 0 <= y <= 1 || return (0, 0.0, 0.0)
    nx, ny = size(p.cell_ids)
    a, b = x*nx/p.width, y*ny
    for j in max(1, ceil(Int,b)):min(ny, floor(Int,b)+1),
        i in max(1, ceil(Int,a)):min(nx, floor(Int,a)+1)
        id = p.cell_ids[i,j]
        id > 0 && return (id, a-i+1, b-j+1)
    end
    (0, 0.0, 0.0)
end

"""Return temperatures in grid-node order as a writable view."""
temperature(p::Plate) = view(p.u, p.node_dofs)

"""Return the integral of temperature over the plate, including partial boundary-element weights."""
total_heat(p::Plate) = dot(p.weights, p.u)

"""
    add_heater!(plate, x, y; power=1.0)

Place a Gaussian source with standard deviation 0.08. Return false outside the
plate or when all eight heaters are in use. Power is the integral of the
unclipped Gaussian, so a heater close to an edge deposits less in the plate.
"""
function add_heater!(p::Plate, x, y; power=1.0)
    isfinite(power) && power >= 0 || throw(ArgumentError("heater power must be finite and nonnegative"))
    length(p.heaters) < MAX_HEATERS && first(locate(p,x,y)) > 0 || return false
    variance = HEATER_RADIUS^2
    load = assemble_load(p, (a,b) -> exp(-((a-x)^2 + (b-y)^2)/(2variance))/(2π*variance))
    push!(p.heaters, Heater(x,y,power,load))
    axpy!(power, load, p.load)
    true
end

"""Remove heater number `i` in placement order and retain the heat already deposited."""
function remove_heater!(p::Plate, i::Integer)
    deleteat!(p.heaters, i)
    fill!(p.load, 0)
    for h in p.heaters
        axpy!(h.power, h.load, p.load)
    end
    p
end

"""Remove all heaters. The plate continues to diffuse its stored heat."""
function clear!(p::Plate)
    empty!(p.heaters)
    fill!(p.load, 0)
    p
end

"""Advance the temperature by `n` backward Euler steps using the cached sparse factorization."""
function step!(p::Plate, n::Integer=1)
    n >= 0 || throw(ArgumentError("number of steps must be nonnegative"))
    for _ in 1:n
        mul!(p.rhs, p.M, p.u)
        axpy!(p.dt, p.load, p.rhs)
        p.edges == :cold && FE.apply_zero!(p.rhs, p.cold)
        p.u .= p.factor \ p.rhs
    end
    p
end

function remesh(old, nx, ny, shape)
    p = Plate(; nx, ny, shape, old.width, old.k, old.dt, old.edges)
    values = temperature(old)
    for (n, node) in enumerate(p.grid.nodes)
        id, a, b = locate(old, node.x...)
        id == 0 && continue
        ll, lr, ur, ul = old.grid.cells[id].nodes
        p.u[p.node_dofs[n]] = (1-b)*((1-a)*values[ll]+a*values[lr]) + b*((1-a)*values[ul]+a*values[ur])
    end
    p.edges == :cold && FE.apply_zero!(p.u, p.cold)
    for h in old.heaters
        add_heater!(p, h.x, h.y; h.power)
    end
    p
end
