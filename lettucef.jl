""
function Sinf(g::Complex{Float64}, d::Int=2)
    if d == 2
        S = 2 / sqrt(8g+1) * ellipticK(-(4g)^2/(8g+1)) / π
    elseif d == 1
        S = 1 / sqrt(4g+1)
    else
        error("d in {1,2}")
    end
    return S
end

function frSinf(w::Vector{Float64}, d::Int=2, numex::Int=1)
    p,c = pctf(numex)
    rg = dropdims(freqresp(p*c,w); dims=(1,2))
    rS = [Sinf(g,d) for g in rg]
    return rS
end

norm2(w,r) = sqrt(integrate(w, (abs.(r)).^2)/π)

"coefficients of 1D finite cyclic sensitivity function"
function modeSN(N::Int, k::Int, m::Int, ::Cyc)
    i = 0:2N
    σ = @. sin(π*i/(2N+1))^2
    ϕ = @. cos(2π*(k-m)*i/(2N+1))/(2N+1) # cis(-2π*(k-m)*i/(2N+1))/(2N+1)
    # Hermitian so the sum in frSN() will be alright and I get Real ϕ
    return σ,ϕ
end

"coeffs of 1D acyclic SN"
function modeSN(N::Int, k::Int, m::Int, ::Acy)
    θ = π/(2N+1)
    i = 1:N
    σ = @. sin((2i-1)θ/2)^2
    ϕ = @. sin((2i-1)k*θ)*sin((2i-1)m*θ)*4/(2N+1)
    return σ,ϕ
end

"forward machine friendly 1D method to human friendly 1D method"
modeSN(N::Int, (k,)::NTuple{1,Int}, (m,)::NTuple{1,Int}, bc::BC) = modeSN(N, k, m, bc)

"coeffs of 2D lattice SN"
function modeSN(N::Int, (k,l)::NTuple{2,Int}, (m,n)::NTuple{2,Int}, bc::BC)
    σx,ϕx = modeSN(N,k,m,bc)
    σy,ϕy = modeSN(N,l,n,bc)
    σ = vec(σx .+ σy')
    ϕ = vec(ϕx .* ϕy')
    return σ,ϕ
end

"frequency response of SN from w applied on node k to output of node m"
function frSN(N::Int64, k, m, w, bc::BC, numex::Int=1)
    p,c = pctf(numex)
    rg = dropdims(freqresp(p*c,w); dims=(1,2))
    σ,ϕ = modeSN(N, k, m, bc)
    r = [sum(ϕ ./ (1 .+ 4 .* σ .* g)) for g in rg]
    # patches 0*Inf=σ[1]*rg[i0] due to integrator at zero frequency with Cyc()
    i0 = findfirst(iszero, w) # any reasonable w input has only one 0 frequency
    if i0 !== nothing && bc isa Cyc
        r[i0] = ϕ[1]
    end
    # if i0 !== nothing && !isfinite(rg[i0])
    #     r[i0] = sum(ϕ[σ .== 0]) # picks out ϕ[1] in Cyc(); sums to 0 in Acy()
    # end 
    return r
end

"transfer functions of example systems"
function pctf(numex::Int=1)
    if numex == 1 # vehicle platoon
        p = tf(1, [0.1,1,0,0])
        c = tf([2,1], [0.05,1])
    elseif numex == 2 # power grid
        p = tf(1, [1,1])
        c = tf(1, [1,0])
    else
        error("i've got only 2 examples")
    end
    return p,c
end

"low-pass filtered impulse response of SN by ifft of freqresp"
function irSN(N::Int, k, m, bc::BC; dw=0.01, wf=1.0)
    wmax = 10.0*wf
    L = nextpow(2, ceil(Int, 2wmax/dw))
    T = 2π/dw
    dt = T/L
    w = dw .* (0:L÷2)
    t = dt .* (0:L-1)

    W = @. 1 / (1 + im*w/wf)^2 # lpf
    H = frSN(N, k, m, w, bc)
    # D = sum(modeSN(N, k, m, bc)[2]) # feedthrough Σϕi
    h = irfft(H .* W, L) ./ dt
    return t, h
end
