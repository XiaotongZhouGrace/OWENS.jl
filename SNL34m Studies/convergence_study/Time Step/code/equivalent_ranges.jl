# Compare unbinned rainflow ranges over the last 34 complete turns.
import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "../../../..")))
import OWENS, DelimitedFiles
out = normpath(joinpath(@__DIR__, "../results"))
function interpolate(t,y,v)
    j = searchsortedlast(t,v)
    j == length(t) && return last(y)
    y[j] + (v-t[j])/(t[j+1]-t[j])*(y[j+1]-y[j])
end
function equivalent(t,y,a,b)
    values = [interpolate(t,y,a);y[(t .> a) .& (t .< b)];interpolate(t,y,b)]
    cycles = OWENS.count_cycles(OWENS.sort_peaks(values)...)
    # 1 Hz equivalent cycles, m=3 is a sensitivity assumption only.
    return cbrt(sum(c.count*c.range^3 for c in cycles)/(b-a))
end
for tag in (isempty(ARGS) ? ["T1","T2","T3"] : ARGS)
    x=DelimitedFiles.readdlm(joinpath(out,tag,"baseline.csv"),',',Float64;skipstart=1)
    t=x[:,1]
    turns=x[:,2]./(2pi)
    n=floor(last(turns))
    a,b=interpolate(turns,t,n-34),interpolate(turns,t,n)
    @assert a>=240 && last(t)≈300
    vals=[equivalent(t,x[:,j],a,b) for j in [11,6]]
    open(joinpath(out,tag,"equivalent_ranges.csv"),"w") do io
        println(io,"shaft_DEL_kNm,blade_equivalent_curvature_per_m")
        println(io,join(vals,","))
    end
    println(tag, " ", vals)
end
