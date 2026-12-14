# Reuse the exact operating case without editing the baseline or package.
using DelimitedFiles
const slices, elements, duration = parse.(Int, ARGS)
const dt = 0.0125
const folder = normpath(joinpath(@__DIR__, "../results/diagnostics", "S$(slices)_E$(elements)_$(duration)s"))
mkpath(folder)
const start_step = max(0, (duration-60)*80)
const frames = round(Int,duration/dt)-start_step
const raw = fill(NaN,2*slices+2,frames)
const heights = zeros(slices)
function capture(t; azi, alwaysrecalc)
    r = OWENSAero.AdvanceTurbineInterpolate(t; azi, alwaysrecalc)
    i = round(Int,t/dt)+1-start_step
    if 1 <= i <= frames
        heights .= vec(r[21])
        raw[1:2,i] .= (t,azi)
        raw[3:2+slices,i] .= r[2][1,:,end]
        raw[3+slices:end,i] .= -r[3][1,:,end] .* cos.(r[22][1,:])
    end
    return r
end
function dumpbin(name,a)
    @assert all(isfinite,a) name
    open(joinpath(folder,name*".bin"),"w") do io
        write(io,Array{Float64}(a))
    end
end
const hook = raw"""
    nodes = Int.(mymesh.structuralNodeNumbers[1,:])
    els = Int.(mymesh.structuralElNumbers[1,1:end-1])
    h = (mymesh.z[nodes] .- rotor_clearance) ./ Blade_Height
    @assert issorted(h) && h ≈ vec(mymesh.structuralSpanLocNorm[1,:])
    writedlm(joinpath(output_dir,"mesh.csv"),hcat(nodes,h,mymesh.x[nodes],mymesh.y[nodes],mymesh.z[nodes], [els;0]),',')
    mapped = fill(NaN,6*length(nodes),frames)
    function record(tm,angle)
        val = OWENS.mapACDMS(tm,angle,mymesh,myel,capture;alwaysrecalc=true)
        i = round(Int,tm/dt)+1-start_step
        if 1 <= i <= frames
            for (j,node) in enumerate(nodes)
                mapped[6j-5:6j,i] .= val[1][6node-5:6node,1]
            end
        end
        return val
    end
    traced_load, rotor_moment_Nm = AerodynamicModels.load_callback(record,false,numTS,delta_t)
"""
const finish = raw"""
    dumpbin("raw",raw)
    dumpbin("nodes",mapped)
    dumpbin("curvature",flap_curvature[1,els,start_step+1:start_step+frames])
    @assert issorted(heights) && 0 < first(heights) < last(heights) < 1
    writedlm(joinpath(folder,"slices.csv"),heights)
    println("Blade nodes: ",length(nodes)," slice range: ",extrema(heights)," frames: ",frames)
"""
source = first(split(read(joinpath(@__DIR__,"vertical_sweep.jl"),String),"# Run each vertical resolution"))
source = replace(source,"nbelem = 60"=>"nbelem = elements",
    r"    aero_callback, rotor_moment_Nm = .*?(?=    t, azimuth, speed,)"s=>hook,
    "    # Sample blade 1"=>finish*"\n    # Sample blade 1")
include_string(Main,source,joinpath(@__DIR__,"instrumented.jl"))
run_case("baseline","DMS","ROM",ROTOR_CLEARANCE_M,folder;RPM=36.75,duration_s=Float64(duration))
