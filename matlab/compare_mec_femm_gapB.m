function cmp = compare_mec_femm_gapB(mecCsv, femmCsv, rotorAngle_deg, stackLength_m, airgapRadius_m)
%COMPARE_MEC_FEMM_GAPB Compare loaded air-gap Br/Bt waveforms at one rotor angle.
% Inputs are the CSVs produced by run_mec_angle_sweep (area-weighted bins
% over the stator-side Airgap annulus) and femm_reference_sweep.lua (mo_getb
% at the same annulus mid-radius, stator frame). Use the MEC value
% mec.network.airgapRadius_m for airgapRadius_m.
% The signed flux over a whole periodic sector is zero by symmetry, so only
% the absolute radial flux is reported.
if nargin<1 || isempty(mecCsv), mecCsv='mec_gapB_sweep.csv'; end
if nargin<2 || isempty(femmCsv), femmCsv='femm_reference_gapB.csv'; end
if nargin<3 || isempty(rotorAngle_deg), rotorAngle_deg=0; end
if nargin<4 || isempty(stackLength_m), stackLength_m=1; end
if nargin<5 || isempty(airgapRadius_m), airgapRadius_m=0.0573667; end
M=read_numeric_csv(mecCsv); F=read_numeric_csv(femmCsv);
Mm=M(abs(M(:,1)-rotorAngle_deg)<1e-7,:);
Ff=F(abs(F(:,1)-rotorAngle_deg)<1e-7,:);
if size(Mm,1)<3 || size(Ff,1)<3
    error('The requested rotor angle is missing from one of the gap-B CSV files.');
end
[thetaM,im]=sort(Mm(:,2)); brM=Mm(im,3); btM=Mm(im,4);
[thetaF,iff]=sort(Ff(:,2)); brF0=Ff(iff,3); btF0=Ff(iff,4);
brF=interp1(thetaF,brF0,thetaM,'linear','extrap');
btF=interp1(thetaF,btF0,thetaM,'linear','extrap');
erBr=brM-brF; erBt=btM-btF;
rmseBr=sqrt(mean(erBr.^2)); rmseBt=sqrt(mean(erBt.^2));
relBr=rmseBr/max(sqrt(mean(brF.^2)),1e-9); relBt=rmseBt/max(sqrt(mean(btF.^2)),1e-9);
thetaRad=thetaM*pi/180;
fluxAbsM=airgapRadius_m*stackLength_m*trapz(thetaRad,abs(brM));
fluxAbsF=airgapRadius_m*stackLength_m*trapz(thetaRad,abs(brF));
figure('Name','MEC vs FEMM air-gap flux density');
subplot(2,1,1); plot(thetaM,brF,'k-',thetaM,brM,'r--','LineWidth',1.2); grid on;
ylabel('B_r (T)'); legend('FEMM','MEC','Location','best');
title(sprintf('Rotor angle %.3f deg: B_r RMSE %.4g T',rotorAngle_deg,rmseBr));
subplot(2,1,2); plot(thetaM,btF,'k-',thetaM,btM,'r--','LineWidth',1.2); grid on;
xlabel('Air-gap angular position (deg)'); ylabel('B_t (T)');
legend('FEMM','MEC','Location','best');
cmp=struct('rotorAngle_deg',rotorAngle_deg,'thetaGap_deg',thetaM, ...
    'BrMEC_T',brM,'BrFEMM_T',brF,'BtMEC_T',btM,'BtFEMM_T',btF, ...
    'BrRMSE_T',rmseBr,'BtRMSE_T',rmseBt,'BrRelativeRMSE',relBr, ...
    'BtRelativeRMSE',relBt,'absoluteFluxMEC_Wb',fluxAbsM,'absoluteFluxFEMM_Wb',fluxAbsF);
fprintf('Air-gap comparison at %.3f deg: Br RMSE %.5g T (%.2f%%), Bt RMSE %.5g T (%.2f%%)\n', ...
    rotorAngle_deg,rmseBr,100*relBr,rmseBt,100*relBt);
fprintf('Absolute radial air-gap flux over the 180-deg sector FEMM/MEC: %.6g / %.6g Wb\n',fluxAbsF,fluxAbsM);
end

function D=read_numeric_csv(f)
if exist('readmatrix','file')==2 || exist('readmatrix','builtin')==5
    D=readmatrix(f,'NumHeaderLines',1);
else
    D=dlmread(f,',',1,0);
end
end
