function write_femm_operating_point(file,drive,theta0,angles,rSample,sectorRepeat)
%WRITE_FEMM_OPERATING_POINT Write the MEC sweep operating point for femm_reference_sweep.lua.
fid=fopen(file,'w');
if fid<0, warning('Could not write %s',file); return; end
fprintf(fid,'-- Written by test_three_phase_mec.m: same operating point as the MEC sweep\n');
fprintf(fid,'id_ref = %.12g\niq_ref = %.12g\npolePairs = %d\ntheta0_deg = %.12g\n', ...
    drive.id_A,drive.iq_A,drive.polePairs,theta0);
fprintf(fid,'turnsScale = %.12g\n',drive.windingTurnsScale);
step=0; if numel(angles)>1, step=angles(2)-angles(1); end
fprintf(fid,'startAngle_deg = %.12g\nendAngle_deg = %.12g\nangleStep_deg = %.12g\n',angles(1),angles(end),step);
fprintf(fid,'sectorRepeat = %d\ngapSampleRadius_m = %.12g\n',sectorRepeat,rSample);
fclose(fid);
end
