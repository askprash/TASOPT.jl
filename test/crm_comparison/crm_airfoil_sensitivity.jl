"""
crm_airfoil_sensitivity.jl

Repeats the CRM evaluation of crm_tasopt_aero.jl with each airfoil database in
src/airfoil_data/ (C.air default, Cl.air lower-surface laminar, E.air aft-undercambered).

Run (from the repository root):
  julia --project=test/optimizer_bench test/crm_comparison/crm_airfoil_sensitivity.jl
Output: test/benchmark_results/crm_comparison/tasopt/tasopt_crm_airfoil_sensitivity.csv
"""

include(joinpath(@__DIR__, "crm_tasopt_aero.jl"))

function airfoil_sensitivity()
    ac = build_crm()
    rows = []
    for airf in ("C.air", "Cl.air", "E.air")
        ac.wing.airsection = aero.airtable(joinpath(TASOPT.__TASOPTroot__, "airfoil_data", airf))
        for Re in (5e6, 30e6)
            for CL in 0.30:0.025:0.65
                r = eval_point!(ac, 0.85, CL; Re=Re)
                push!(rows, (airfoil=airf, sweep="CL", M=0.85, CL=CL, Re=Re, CD_WBT=r.CD_WBT, CD_WB=r.CD_WB,
                             CDwing=r.CDwing, CDwing_fric=r.CDwing_fric, CDwing_pres=r.CDwing_pres))
            end
            for M in 0.70:0.005:0.92
                r = eval_point!(ac, M, 0.50; Re=Re)
                push!(rows, (airfoil=airf, sweep="M", M=M, CL=0.50, Re=Re, CD_WBT=r.CD_WBT, CD_WB=r.CD_WB,
                             CDwing=r.CDwing, CDwing_fric=r.CDwing_fric, CDwing_pres=r.CDwing_pres))
            end
        end
    end
    write_csv(joinpath(OUTDIR, "tasopt_crm_airfoil_sensitivity.csv"), rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    airfoil_sensitivity()
end
