function simlat(N::Int, bc::BC)
    p = defP(N, bc)
    C,n = p.C, p.n
    Z0 = zeros(n+1,1,N,N)
    tspan = (0.0,200π)
    
    prob = RODEProblem(rhslat, Z0, tspan, p; rand_prototype = zeros(N,N))
    sol = solve(prob, RandomEM(), save_noise=true, dt=1/100)

    nt = length(sol.t)
    icol = div(N+1,2)
    v = Array{Float64}(undef, nt, N)
    for t in 1:nt
        x = @view sol.u[t][1:n,1,:,icol]
        v[t,:] = vec(C*x) + sol.W[:,icol,t]
    end
    return sol.t, v
end

function rhslat(dZ, Z, p, t, W)
    (; A, B, C, Ak, Bk, Ck, Dk, L, n) = p
    N = size(Z,3)
    X = @view Z[1:n,:,:,:] # nx1xNxN
    Ξ = @view Z[end,1,:,:] # NxN
    @tullio V[i,k,l,m] := C[i,j] * X[j,k,l,m] # 1x1xNxN = 1xn * nx1xNxN
    dV = reshape(V,N,N) + W # NxN
    J = Ck*Ξ + Dk*dV # NxN
    U = reshape(L*J + J*L, 1,1,N,N) # 1x1xNxN
    dX = @view dZ[1:n,:,:,:]
    @tullio dX[i,k,l,m] = A[i,j] * X[j,k,l,m] # nx1xNxN = nxn * nx1xNxN
    @tullio dX[i,k,l,m] += B[i,j] * U[j,k,l,m] # nx1xNxN = nx1 * 1x1xNxN
    dZ[end,1,:,:] .= Ak.*Ξ .+ Bk.*dV
end

function simstr(N::Int, bc::BC)
    p = defP(N, bc)
    n,C = p.n, p.C
    Z0 = zeros(n+1,N)
    tspan = (0.0,100π)

    prob = RODEProblem(rhstr, Z0, tspan, p; rand_prototype = zeros(N))
    sol = solve(prob, RandomEM(), save_noise=true, dt=1/100)

    nt = length(sol.t)
    v = Array{Float64}(undef,nt,N)
    for t in 1:nt
        x = @view sol.u[t][1:n,:]
        v[t,:] = vec(C*x) + sol.W[:,t]
    end
    return sol.t, v
end

function rhstr(dZ,Z,p,t,W)
    (; A, B, C, Ak, Bk, Ck, Dk, Bin, n) = p
    N = size(Z,2)
    X = @view Z[1:n,:] # nxN
    Ξ = @view Z[end,:] # N
    # V = C * X # 1xN = 1xn * nxN
    dV = vec(C*X) + W # Nx1
    Ve = Bin*dV # Nx1
    Je = Ck*Ξ + Dk*Ve # Nx1
    J = reshape(-Bin'*Je, 1,N)
    dZ[1:n,:] = A*X + B*J # nxN = nxn * nxN + nx1 * 1xN
    dZ[end,:] = Ak*Ξ + Bk*Ve
end

function defP(N::Int, bc::BC)
    A,B,C = float.(pcss('p'))
    Ak,Bk,Ck,Dk = float.(pcss('c'))
    L = laplat(N, bc)
    Bin = incstr(N, bc)
    p = DefParams(A,B,C,Ak,Bk,Ck,Dk,L,Bin,size(A,1))
end

struct DefParams{TL,TB}
    A::Matrix{Float64}; B::Matrix{Float64}; C::Matrix{Float64}
    Ak::Float64; Bk::Float64; Ck::Float64; Dk::Float64
    L::TL; Bin::TB
    n::Int
end

function laplat(N::Int, ::Cyc)
    L = spdiagm(-1 => ones(N-1), 0 => fill(-2.0, N), 1 => ones(N-1))
    L[1,N] = L[N,1] = 1
    return L
end

function laplat(N::Int, ::Acy)
    d = fill(-2,N)
    d[end] = -1
    L = SymTridiagonal(d, fill(1,N-1))
end

"incidence matrix B: B'B=-L"
function incstr(N::Int, bc::BC)
    B = spdiagm(0 => ones(N), -1 => -ones(N-1))
    if bc isa Cyc
        B[1,N] = -1
    end
    return B
end

function pcss(pc::Char, numex::Int=1)
    haskey(SS, (numex, pc)) ||
        error("example $numex {1,2}, mode '$pc' {'p','c'}")
    s = SS[(numex, pc)]
    return s.A, s.B, s.C, s.D
end

const SS = Dict(
    (1,'p') => (A = [0 1 0; 0 0 1; 0 0 -10],
                B = [0; 0; 10;;],
                C = [1 0 0],
                D = [0;;]),
    (1,'c') => (A = -20, B = 1, C = -780, D = 40),
    (2,'p') => (A = [-1;;], B = [1;;], C = [1;;], D = [0;;]),
    (2,'c') => (A = 0, B = 1, C = 1, D = 0),
)
