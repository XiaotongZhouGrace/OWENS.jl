# SNL34mVAWTNormalOperation.jl adapted for a fixed wind and a variable RPM grid.
import Pkg
Pkg.activate(normpath(joinpath(@__DIR__, "../../../..")))
import OWENS, OWENSAero, FLOWMath, QuadGK
const path = normpath(joinpath(@__DIR__, "../../../../examples/SNL34m"))
const out = normpath(joinpath(@__DIR__, "../results"))
const Vinf = 10.0
const towerHeight = 7.0
const speeds = 28.0:0.25:38.0
mkpath(out)
inp = OWENS.MasterInput(joinpath(path,"SNL34m_Inputs.yml"))
(;rho, Nslices, ntheta, RPM, eta, Nbld, Blade_Height, Blade_Radius, delta_t, numTS,
  ntelem, nbelem, ncelem, nselem, turbineType) = inp
AeroModel = "DMS"
ifw = false
adi_lib = ifw_libfile = nothing
adi_rootname = path * inp.adi_rootname
windINPfilename = path * inp.windINPfilename
NuMad_geom_xlscsv_file_twr = "$(path)$(inp.NuMad_geom_xlscsv_file_twr)"
NuMad_mat_xlscsv_file_twr = "$(path)$(inp.NuMad_mat_xlscsv_file_twr)"
NuMad_geom_xlscsv_file_bld = "$(path)$(inp.NuMad_geom_xlscsv_file_bld)"
NuMad_mat_xlscsv_file_bld = "$(path)$(inp.NuMad_mat_xlscsv_file_bld)"
NuMad_geom_xlscsv_file_strut = "$(path)$(inp.NuMad_geom_xlscsv_file_strut)"
NuMad_mat_xlscsv_file_strut = "$(path)$(inp.NuMad_mat_xlscsv_file_strut)"

# Reconstruct the curved blade and integrate its projected swept area.
controlpts = [3.6479257474344826, 6.226656883619295, 9.082267631309085, 11.449336766507562, 13.310226748873827, 14.781369210504563, 15.8101544043681, 16.566733104331984, 17.011239869982738, 17.167841319391137, 17.04306679619916, 16.631562597633675, 15.923729603782338, 14.932185789551408, 13.62712239754136, 12.075292152969496, 10.252043906945818, 8.124505683235517, 5.678738418596312, 2.8959968657512207]
shapeZ = collect(range(0,Blade_Height,length=60))
shapeX = OWENS.safeakima(collect(range(0,Blade_Height,length=length(controlpts)+2)),
                         [0.0;controlpts;0.0],shapeZ)
shapeX .= shapeX ./ maximum(shapeX) .* Blade_Radius
area = 2 * first(QuadGK.quadgk(FLOWMath.Akima(shapeZ,shapeX),0,Blade_Height,atol=1e-10))

# Initialize the turbine once. Only the steady aerodynamic solver runs in the sweep.
OWENS.setupOWENS(OWENSAero,path;
    rho,
    Nslices,
    ntheta,
    RPM,
    Vinf,
    eta,
    B = Nbld,
    H = Blade_Height,
    R = Blade_Radius,
    shapeZ,
    shapeX,
    shapeY = zero(shapeX),
    ifw,
    delta_t,
    numTS,
    adi_lib,
    adi_rootname,
    AD15hubR = 0.0,
    windINPfilename,
    ifw_libfile,
    NuMad_geom_xlscsv_file_twr,
    NuMad_mat_xlscsv_file_twr,
    NuMad_geom_xlscsv_file_bld,
    NuMad_mat_xlscsv_file_bld,
    NuMad_geom_xlscsv_file_strut,
    NuMad_mat_xlscsv_file_strut,
    Htwr_base=towerHeight,
    ntelem,
    nbelem,
    ncelem,
    nselem,
    joint_type = 0,
    strut_twr_mountpoint = [0.03,0.97],
    strut_bld_mountpoint = [0.03,0.97],
    AeroModel,
    DynamicStallModel="BV",
    RPI=true,
    cables_connected_to_blade_base = true,
    angularOffset = pi/2,
    meshtype = turbineType)

function evaluate(rpm)
    omega = rpm * 2pi / 60
    state = OWENSAero.steadyTurb(;omega,Vinf)
    power, torque = state[18], state[20]
    @assert isfinite(power) && isapprox(power,omega*torque,rtol=1e-8)
    return (Vinf,rpm,omega*Blade_Radius/Vinf,torque/1000,power/1000,
            power/(0.5*rho*area*Vinf^3),area,ntheta,Nslices)
end

rows = evaluate.(speeds)
best = rows[argmax(getindex.(rows,5))]
println("Best sampled point: ",best)
open(joinpath(out,"aerodynamic_sweep.csv"),"w") do io
    println(io,"wind_m_s,rotor_rpm,tsr,aero_torque_kNm,aero_power_kW,cp,area_m2,azimuth_steps,slices")
    for row in rows
        println(io,join(row,","))
    end
end
