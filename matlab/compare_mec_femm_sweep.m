function cmp = compare_mec_femm_sweep(mecCsv, femmCsv)
%COMPARE_MEC_FEMM_SWEEP Compare torque-angle and flux-linkage CSVs from MEC and FEMM.
% Both files are full-machine torque and per-sector flux linkage for the
% same turns. Errors are normalised by the FEMM RMS value over the sweep
% (not by individual near-zero samples).
if nargin<1 || isempty(mecCsv), mecCsv='mec_torque_sweep.csv'; end
if nargin<2 || isempty(femmCsv), femmCsv='femm_reference_torque.csv'; end
M=read_numeric_csv(mecCsv);
F=read_numeric_csv(femmCsv);
thM=M(:,1); tM=M(:,5); thF=F(:,1); tF=F(:,7);
tFi=interp1(thF,tF,thM,'linear','extrap');
err=tM-tFi;
rmse=sqrt(mean(err.^2));
rel=rmse/max(sqrt(mean(tFi.^2)),1e-9);
mae=mean(abs(err));
ppM=max(tM)-min(tM); ppF=max(tFi)-min(tFi);
psiRel=nan(1,3); psiM=[]; psiF=[];
if size(M,2)>=12 && size(F,2)>=10
    psiM=M(:,10:12);
    psiF=interp1(thF,F(:,8:10),thM,'linear','extrap');
    for p=1:3
        psiRel(p)=sqrt(mean((psiM(:,p)-psiF(:,p)).^2))/max(sqrt(mean(psiF(:,p).^2)),1e-12);
    end
end
figure('Name','MEC vs FEMM torque-angle comparison');
plot(thF,tF,'k-o','LineWidth',1.2); hold on;
plot(thM,tM,'r-s','LineWidth',1.2); grid on;
xlabel('Mechanical rotor angle (deg)'); ylabel('Full-machine torque (N m)');
legend('FEMM periodic-air-gap integral','Mesh-based MEC','Location','best');
title(sprintf('Torque: RMSE %.4g N m (%.2f%% of FEMM RMS)',rmse,100*rel));
cmp=struct('rotorAngle_deg',thM,'torqueMEC_Nm',tM,'torqueFEMM_Nm',tFi, ...
    'error_Nm',err,'RMSE_Nm',rmse,'MAE_Nm',mae,'relativeRMSE',rel, ...
    'peakToPeakMEC_Nm',ppM,'peakToPeakFEMM_Nm',ppF,'meanMEC_Nm',mean(tM),'meanFEMM_Nm',mean(tFi), ...
    'fluxLinkageMEC_Wb',psiM,'fluxLinkageFEMM_Wb',psiF,'fluxLinkageRelativeRMSE',psiRel);
fprintf('MEC/FEMM torque sweep: RMSE %.6g N.m (%.3f%% of FEMM RMS), MAE %.6g N.m\n',rmse,100*rel,mae);
fprintf('  mean torque FEMM/MEC %.6g / %.6g N.m, peak-to-peak FEMM/MEC %.6g / %.6g N.m\n',mean(tFi),mean(tM),ppF,ppM);
if all(isfinite(psiRel))
    fprintf('  flux-linkage relative RMSE A/B/C: %.3f / %.3f / %.3f %%\n',100*psiRel);
end
end

function D=read_numeric_csv(f)
if exist('readmatrix','file')==2 || exist('readmatrix','builtin')==5
    D=readmatrix(f,'NumHeaderLines',1);
else
    D=dlmread(f,',',1,0);
end
end
