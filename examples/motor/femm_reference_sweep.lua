-- FEMM 4.2 Lua reference sweep for motor.fem
-- Uses the model's Periodic Air Gap boundary bc_ag2 and the three circuits.
-- Circuit/phase map: Circs0 = A, Circs1 = B, Circs2 = C.
-- Run from FEMM's Lua console or: femm.exe -lua-script=femm_reference_sweep.lua
--
-- The operating point is read from femm_operating_point.lua when that file
-- exists (test_three_phase_mec.m writes it), so FEMM and the MEC use the
-- same id/iq, theta0, turns and angles. The defaults below are used otherwise.
--
-- Notes on FEMM's Lua 4.0:
--  * Lua 4.0's math library works in degrees unless built otherwise, so the
--    helpers below detect the convention at run time instead of assuming
--    radians and a global "pi" (the previous script assumed both).
--  * the block labels have 1 turn each, so a coil with N turns is modelled by
--    a circuit current N*I (same ampere-turns); flux linkage is scaled back by N.

modelFile = "motor.fem"
workFile = "motor_reference_sweep_work.fem"
gapBoundary = "bc_ag2"

-- Defaults (overridden by femm_operating_point.lua)
id_ref = 0.0              -- A peak
iq_ref = 5.0              -- A peak
polePairs = 10
theta0_deg = -30.0        -- rotor d-axis offset from phase-A axis (MATLAB: mec_dq_theta0)
turnsScale = 1            -- turns per FEMM block-label turn
startAngle_deg = 0.0
endAngle_deg = 18.0
angleStep_deg = 1.0
sectorRepeat = 2
nGapSamples = 360
gapSampleRadius_m = 0.0573666666667   -- mid-radius of the stator-side Airgap annulus

cfg = openfile("femm_operating_point.lua", "r")
if cfg then
    closefile(cfg)
    dofile("femm_operating_point.lua")
end

PI_ = 3.14159265358979323846
if abs(sin(90) - 1) < 1e-9 then TRIG_DEG = 1 else TRIG_DEG = 0 end
function sind(a) if TRIG_DEG == 1 then return sin(a) else return sin(a*PI_/180) end end
function cosd(a) if TRIG_DEG == 1 then return cos(a) else return cos(a*PI_/180) end end

open(modelFile)
mi_saveas(workFile)

torqueFile = openfile("femm_reference_torque.csv", "w")
gapFile = openfile("femm_reference_gapB.csv", "w")
write(torqueFile, "rotorAngle_deg,thetaElectrical_deg,Ia_A,Ib_A,Ic_A,Tsector_Nm,Tfull_Nm,psiA_Wb,psiB_Wb,psiC_Wb\n")
write(gapFile, "rotorAngle_deg,thetaGap_deg,Br_T,Bt_T\n")

nSteps = floor((endAngle_deg - startAngle_deg)/angleStep_deg + 0.5)
for k = 0, nSteps do
    thetaM = startAngle_deg + k*angleStep_deg
    thetaE = polePairs*thetaM + theta0_deg
    -- Inverse Park transform (amplitude invariant); id/iq and phase currents are peak.
    ia = id_ref*cosd(thetaE) - iq_ref*sind(thetaE)
    ib = id_ref*cosd(thetaE-120) - iq_ref*sind(thetaE-120)
    ic = id_ref*cosd(thetaE+120) - iq_ref*sind(thetaE+120)

    mi_modifycircprop("Circs0", 1, ia*turnsScale)
    mi_modifycircprop("Circs1", 1, ib*turnsScale)
    mi_modifycircprop("Circs2", 1, ic*turnsScale)
    -- Periodic-air-gap boundary property 10 is the inner (rotor) angle.
    mi_modifyboundprop(gapBoundary, 10, thetaM)
    mi_analyze(1)
    mi_loadsolution()

    Tsector = mo_gapintegral(gapBoundary, 0)
    Tfull = sectorRepeat*Tsector
    ca, va, psia = mo_getcircuitproperties("Circs0")
    cb, vb, psib = mo_getcircuitproperties("Circs1")
    cc, vc, psic = mo_getcircuitproperties("Circs2")
    write(torqueFile, format("%.9g,%.9g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g,%.12g\n",
        thetaM, thetaE, ia, ib, ic, Tsector, Tfull, psia*turnsScale, psib*turnsScale, psic*turnsScale))

    -- Br, Bt in the stator frame at the MEC sampling radius (meshed stator-side annulus).
    for j = 0, nGapSamples do
        thetaGap = 180.0*j/nGapSamples
        x = gapSampleRadius_m*cosd(thetaGap)
        y = gapSampleRadius_m*sind(thetaGap)
        bx, by = mo_getb(x, y)
        Br = bx*cosd(thetaGap) + by*sind(thetaGap)
        Bt = -bx*sind(thetaGap) + by*cosd(thetaGap)
        write(gapFile, format("%.9g,%.9g,%.12g,%.12g\n", thetaM, thetaGap, Br, Bt))
    end
    mo_close()
end

closefile(torqueFile)
closefile(gapFile)
mi_close()
print("FEMM reference sweep complete: femm_reference_torque.csv and femm_reference_gapB.csv")
