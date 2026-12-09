include("SensitiveLettuce.jl")
using .SensitiveLettuce
using Primes
using Plots

"fig 3: blue g plane contour"
function pltSinf(d::Int=2)
    gre = -0.5:0.003:0.1
    gim = -0.3:0.003:0.3
    v = [Sinf(x + im*y,d) for y in gim, x in gre]
    sing = [-0.25,-0.125]
    contour(gre, gim, log.(abs.(v));
            c=reverse(cgrad(:ice)),
            cbar=:false,
            aspect_ratio=:equal,
            grid=false)
    xlims!(minimum(gre), maximum(gre))
    ylims!(minimum(gim), maximum(gim))
    vline!(sing[1:d]; ls=:dot, c=:gray, lw=0.5, label="")
    hline!([0]; ls=:dot, c=:gray, lw=0.5, label="")
end

"fig 3: yellow nyquist"
function pltNyq(numex::Int=1)
    p,c = pctf(numex)
    nyre, nyim, wout = SensitiveLettuce.ControlSystems.nyquist(p*c)
    plot!(nyre[1,1,:], nyim[1,1,:];
          c=:goldenrod, label="")
end

"fig 4: frequency response of S_inf"
function pltfrSinf(numex::Int=1)
    p = plot(yscale=:log10, xscale=:log10)
    w = exp10.(LinRange(-2,2,10000))
    lss = [:dot,:solid]
    for d = 1:2
        r = frSinf(w,d,numex)
        plot!(w, abs.(r);
             c=:goldenrod, ls=lss[d], label="")
    end
    return p
end

nodec(N,d) = ntuple(_->N+1,d) # center node index

"fig 5: norm difference between S_inf and S_N"
function pltH2conv(Ns::Vector{Int64}, d::Int=2, numex::Int=1)
    p = plot(yscale=:log10)
    w = exp10.(LinRange(-2,0,5000)) # lol pass filter
    rinf = frSinf(w,d,numex)
    ninf = norm2(w,rinf)
    cases = [(M=N->N, bc=Cyc(), msc=:white, mc=:steelblue),
             (M=N->2N+1, bc=Acy(), msc=:steelblue, mc=:white)]
    for c in cases
        ndiff = [abs(norm2(w, frSN(c.M(N),nodec(N,d),nodec(N,d),w,c.bc,numex)) - ninf) for N in Ns]
        scatter!(Ns, ndiff;
                 markerstrokecolor=c.msc, markercolor=c.mc, label="")
    end
    return p
end

"fig 6: frequency response of S_N for varying N"
function pltFRSN(Ns::Vector{Int64}, d::Int=2)
    p = plot(xlims=(1e-2,1e2), ylims=(1e-5,2),
             yscale=:log10, xscale=:log10,)
    w = [10.0^t for t in range(-2.0,2.0,10000)]
    for N in Ns
        # r = frSN(N,nodec(N,d),nodec(N,d),w,Cyc())
        r = frSN(2N+1,nodec(N,d),nodec(N,d),w,Acy())
        plot!(w, abs.(r);
              palette=:Blues,
              label="N="*string(N), legend=:bottomright)
        display(p)
    end
    return p
end

"fig 7,8: frequency response of S_N from varying w location to center node"
function pltFRSNh(N::Int)
    p = plot(legend=false)
    w = [10.0^t for t in range(-2.0,0.0,5000)]
    for h = 0:N
        r = frSN(N,(N+1-h,N+1),(N+1,N+1),w,Cyc())
        # r = frSN(N,N+1-h,N+1,w,Cyc());
        # r = frSN(2N+1,(N+1-h,N+1),(N+1,N+1),w,Acy())
        # r = frSN(2N+1,N+1-h,N+1,w,Acy())
        # r = frSN(2N+1,(N+1+h,N+1),(N+1,N+1),w,Acy())
        # r = frSN(2N+1,N+1+h,N+1,w,Acy())
        plot!(w,abs.(r);
              palette=palette(:Blues,N+1),
              xlims=(1e-2,1), ylims=(1e-8,1),
              xscale=:log10, yscale=:log10)
        display(p)
    end
    return p
end

function pltIRSNh(N::Int)
    p = plot(layout=(2,1),legend=false)
    for h = 10:N
        # t,r = irSN(N,(N+1-h,N+1),(N+1,N+1),Cyc())
        # r1 = irSN(N,N+1-h,N+1,Cyc())[2]
        # t,r = irSN(2N+1,(N+1-h,N+1),(N+1,N+1),Acy())
        # r1 = irSN(2N+1,N+1-h,N+1,Acy())[2]
        t,r = irSN(2N+1,(N+1+h,N+1),(N+1,N+1),Acy())
        r1 = irSN(2N+1,N+1+h,N+1,Acy())[2]
        plot!(t,r; subplot=1, palette=palette(:Blues,N-9))
        plot!(t,r1; subplot=2, palette=palette(:Blues,N-9))
        display(p)
    end
    return p
end

# t,v = simlat(N,bc)
# t,v = simstr(N,bc)
"fig 9: time domain response of (center) column to white noise applied on every node"
function pltSIM(t,v, delta=1.0)
    (nt, N) = size(v)
    vr = delta*collect(N-1:-1:0)'
    vv = v.+vr;
    plot(t, vv;
         palette=palette(:Blues,N),
         xlims=(0,100π), ylims=(minimum(vv), maximum(vv)), legend=false)
end

"fft analysis of time domain response"
function pltSIMf(t,v)
    dt = 1/100
    lt = length(t)
    N = size(v,2)
    w = 2π*SensitiveLettuce.FFTW.rfftfreq(lt, 1/dt)
    vf = SensitiveLettuce.FFTW.rfft(v,1)*dt
    plot(w[2:end], abs.(vf[2:end,:]);
         palette=palette(:Blues,N),
         xscale=:log10, yscale=:log10,
         xlims=(1e-2,1e2), ylims=(1e-4,1e2),
         legend=false)
end

"post processing for me not for thee"
function postplot(fname::AbstractString, p=Plots.current();
                  dpi::Int=300, cborder=:gray)
    base, ext = splitext(fname)
    ext = isempty(ext) ? ".pdf" : lowercase(ext)
    ext in (".pdf", ".png") ||
        throw(ArgumentError("pdf or png svp"))
    pngflag = ext == ".png"
    outfile = base * ext
    pdffile = pngflag ? tempname() * ".pdf" : outfile

    plot!(p; ticks=false, bordercolor=cborder)
    savefig(p, pdffile)
    run(`pdfcrop $pdffile $pdffile`)
    if pngflag
        run(`gs -dSAFER -dBATCH -dNOPAUSE -sDEVICE=png16m -r$dpi
                -sOutputFile=$outfile $pdffile`)
        rm(pdffile)
    end
    return outfile
end
