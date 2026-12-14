# Reuse the DMS/ROM model in an isolated Julia process for each grid.
p = joinpath(@__DIR__, "mechanical_sweep.jl")
source = first(split(read(p,String), "# Independent controller targets"))
case = only(ARGS)
bins, dt = Dict("reference"=>(30,0.05),"A"=>(30,0.025),"B"=>(60,0.025))[case]
folder = normpath(joinpath(@__DIR__, "../results/validation_36.75",case))
mkpath(folder)
@assert occursin("ntheta = 30",source) && occursin("delta_t = 0.05",source)
# Monitor every coupling evaluation without changing the load returned to OWENS.
source = replace(source,"ntheta = 30"=>"ntheta = $bins","delta_t = 0.05"=>"delta_t = $dt",
    "aero=aero_callback,"=>"aero=traced_load,",
    "    t, azimuth, speed, _,"=>"""
    function traced_load(tm, angle)
        val = aero_callback(tm, angle)
        if tm > 100
            println(trace, tm+delta_t, ",", angle/(2pi/ntheta), ",", val[1][6]/1000, ",", OWENSAero.last_step1)
        end
        return val
    end
    t, azimuth, speed, _,""")
include_string(Main,source,p)
const trace = open(joinpath(folder,"coupling.csv"),"w")
println(trace,"time_s,azimuth_bins,aero_kNm,last_step")
try
    run_case("baseline","DMS","ROM",ROTOR_CLEARANCE_M,folder;RPM=36.75,duration_s=300.0)
finally
    close(trace)
end
