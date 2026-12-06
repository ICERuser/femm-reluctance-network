function cmp = compare_mec_femm(mec, sol, opts)
%COMPARE_MEC_FEMM Compare an MEC solution with the FEMM .ANS solution.
% Valid only for the same geometry, rotor angle (0) and circuit currents as
% the supplied .ans file (here: zero current, no-load).
%
% FEMM B per triangle: B = (dAz/dy, -dAz/dx) from the nodal Az of the .ans.
% Compared quantities:
%   * area-weighted vector-B error, overall and per material
%   * stator A_z (MEC stream function vs FEMM nodal A, both 0 at the outer boundary)
%   * circuit flux linkage, FEMM definition turns*L*mean(A) over each coil region
%   * Arkkio air-gap torque on the same cells for both fields, and the
%     absolute radial air-gap flux
% No-load torque at the symmetric rotor position is close to zero, so a
% relative torque error is not meaningful there; the absolute difference is reported.
if nargin<3 || isempty(opts), opts=struct(); end %#ok<NASGU>
if ~isfield(mec.mesh,'nodeExtra') || any(~isfinite(mec.mesh.nodeExtra(:,1)))
    error('FEMM nodal Az values are unavailable in the parsed .ans mesh.');
end
mesh=mec.mesh; tri=mesh.triangles; xy=mesh.nodes; Az=mesh.nodeExtra(:,1);
N=mec.network;
n=size(tri,1);
x=reshape(xy(tri,1),n,3); y=reshape(xy(tri,2),n,3); a=reshape(Az(tri),n,3);
twiceA=(x(:,2)-x(:,1)).*(y(:,3)-y(:,1))-(x(:,3)-x(:,1)).*(y(:,2)-y(:,1));
dAdx=(a(:,1).*(y(:,2)-y(:,3))+a(:,2).*(y(:,3)-y(:,1))+a(:,3).*(y(:,1)-y(:,2)))./twiceA;
dAdy=(a(:,1).*(x(:,3)-x(:,2))+a(:,2).*(x(:,1)-x(:,3))+a(:,3).*(x(:,2)-x(:,1)))./twiceA;
Bf=[dAdy,-dAdx];
Bm=sol.cellBxy_T;
if size(Bm,1)~=n, error('MEC and FEMM element counts do not match.'); end
w=mesh.elementArea(:); err=Bm-Bf;
vecRmse=sqrt(sum(w.*sum(err.^2,2))/sum(w));
femmRms=sqrt(sum(w.*sum(Bf.^2,2))/sum(w));
magF=sqrt(sum(Bf.^2,2)); magM=sqrt(sum(Bm.^2,2));
magRmse=sqrt(sum(w.*(magM-magF).^2)/sum(w));
cc=corrcoef(magF,magM); corrMag=cc(1,2);

% Per-material relative vector-B error.
mats=unique(N.cellMaterialName);
perMat=struct('material',{},'relativeVectorBRMSE',{},'cells',{});
for k=1:numel(mats)
    c=strcmp(N.cellMaterialName,mats{k});
    den=sum(w(c).*sum(Bf(c,:).^2,2));
    if den<=0, continue; end
    perMat(end+1)=struct('material',mats{k}, ...
        'relativeVectorBRMSE',sqrt(sum(w(c).*sum(err(c,:).^2,2))/den),'cells',sum(c)); %#ok<AGROW>
end

% Stator A_z.
An=sol.statorNodeAz_Wbpm; ok=isfinite(An);
Aref=Az-Az(N.statorA.rootNode);
aRmse=sqrt(mean((An(ok)-Aref(ok)).^2)); aRel=aRmse/sqrt(mean(Aref(ok).^2));

% Flux linkage (FEMM A on the same coil regions, same turns scale).
nc=numel(mec.model.circuitOrder); psiF=zeros(nc,1);
ts=1; if isfield(sol.network,'windingTurnsScale'), ts=sol.network.windingTurnsScale; end
for q=1:numel(N.coilRegions)
    C=N.coilRegions(q); if isempty(C.cells), continue; end
    ar=N.cellArea(C.cells); Am=mean(Aref(tri(C.cells,:)),2);
    psiF(C.circuitIndex)=psiF(C.circuitIndex)+C.turns*ts*mec.model.stackLength*sum(ar.*Am)/sum(ar);
end
psiM=sol.fluxLinkageCircuit_Wb(:);

% Air-gap torque (Arkkio) and absolute radial flux on identical cells.
[Tf,fluxAbsF]=arkkio(N,Bf,mec.model.stackLength);
[Tm,fluxAbsM]=arkkio(N,Bm,mec.model.stackLength);

cmp=struct('elementCount',n,'AzNodeCount',numel(Az),'vectorBRMSE_T',vecRmse, ...
    'FEMMVectorBRMS_T',femmRms,'relativeVectorBRMSE',vecRmse/max(femmRms,eps), ...
    'magnitudeBRMSE_T',magRmse,'magnitudeCorrelation',corrMag, ...
    'perMaterial',perMat, ...
    'statorAzRMSE_Wbpm',aRmse,'statorAzRelativeRMSE',aRel, ...
    'fluxLinkageFEMM_Wb',psiF,'fluxLinkageMEC_Wb',psiM,'circuitNames',{mec.model.circuitOrder}, ...
    'FEMMTorqueNm',Tf,'MECTorqueNm',Tm,'torqueAbsoluteErrorNm',abs(Tm-Tf), ...
    'FEMMAirgapAbsoluteFluxWb',fluxAbsF,'MECAirgapAbsoluteFluxWb',fluxAbsM, ...
    'FEMMCellB_T',Bf,'MecCellB_T',Bm);
cmp.rotorAngle_deg=get_net(sol.network,'rotorAngle_deg',0);
cmp.windingMMFMax_At=max(abs(get_net(sol.network,'branchMMF_winding_At',0)));
fprintf('\nMEC / FEMM comparison (same .ans operating point required)\n');
fprintf('  Element vector-B RMSE: %.6g T (relative %.3f %%)\n',vecRmse,100*cmp.relativeVectorBRMSE);
for k=1:numel(perMat)
    fprintf('     %-16s %.3f %%\n',perMat(k).material,100*perMat(k).relativeVectorBRMSE);
end
fprintf('  |B| RMSE:              %.6g T (corr %.5f)\n',magRmse,corrMag);
fprintf('  Stator Az RMSE:        %.4g Wb/m (relative %.3f %%)\n',aRmse,100*aRel);
for k=1:nc
    fprintf('  Flux linkage %-7s   FEMM %+.6g  MEC %+.6g Wb\n',mec.model.circuitOrder{k},psiF(k),psiM(k));
end
fprintf('  Air-gap torque FEMM:   %.6g N.m  (Arkkio on FEMM B, same cells)\n',Tf);
fprintf('  Air-gap torque MEC:    %.6g N.m  (|difference| %.4g N.m)\n',Tm,abs(Tm-Tf));
fprintf('  |Air-gap radial flux| FEMM/MEC: %.6g / %.6g Wb\n',fluxAbsF,fluxAbsM);
end

function [T,fluxAbs]=arkkio(N,B,L)
m=N.torqueAirgapCellMask(:); xy=N.cellCentroids(m,:); A=N.cellArea(m);
r=sqrt(sum(xy.^2,2)); th=atan2(xy(:,2),xy(:,1));
Br=B(m,1).*cos(th)+B(m,2).*sin(th); Bt=-B(m,1).*sin(th)+B(m,2).*cos(th);
ri=N.torqueAnnulusInnerRadius_m; ro=N.torqueAnnulusOuterRadius_m; rep=N.sectorRepeatCount;
T=rep*L/(N.mu0*(ro-ri))*sum(r.*Br.*Bt.*A);
fluxAbs=rep*L*sum(abs(Br).*A)/(ro-ri);
end

function v=get_net(N,name,d)
if isfield(N,name), v=N.(name); else, v=d; end
end
