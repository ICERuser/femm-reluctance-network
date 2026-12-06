function [F, info] = mec_winding_mmf(N, cellXY, Icir, turnScale)
%MEC_WINDING_MMF Branch MMF of the coil currents (reduced scalar potential).
% Each circuit-assigned block label carries I_circuit*turns*turnScale
% ampere-turns, spread over its meshed region as area-weighted
% sub-filaments. The source field H_s of a 2-D line current integrates
% along a straight segment to I*dtheta/(2*pi), dtheta being the subtended angle.
%
% Periodicity: the model is one sector of a machine with sectorRepeatCount
% identical copies (FEMM BdryType 4, same current in every copy), so the
% source field includes every image filament. Without the images, Ampere's
% law fails on loops that go once around the sector. Branch end b is
% rotated by shiftB sectors so the two endpoints are geometric neighbours.
%
% cellXY are the dual-point positions at the current rotor angle (rotor
% cells rigidly rotated, never wrapped).
a=N.branchCells(:,1); b=N.branchCells(:,2);
pa=cellXY(a,:); pb=cellXY(b,:);
sector=N.sectorAngle_rad; rep=N.sectorRepeatCount;
sh=N.branchShiftB(:);
if any(sh~=0)
    ang=sh*sector; c=cos(ang); s=sin(ang);
    pb=[c.*pb(:,1)-s.*pb(:,2), s.*pb(:,1)+c.*pb(:,2)];
end
F=zeros(size(a));
nSrc=0;
coil=N.coilRegions;
for q=1:numel(coil)
    ci=coil(q).circuitIndex;
    if ci<1 || ci>numel(Icir), continue; end
    Itot=Icir(ci)*coil(q).turns*turnScale;
    if abs(Itot)<eps, continue; end
    nSrc=nSrc+1;
    fxy=coil(q).filamentXY; fw=coil(q).filamentWeight;
    for f=1:size(fxy,1)
        for j=0:rep-1
            cj=cos(j*sector); sj=sin(j*sector);
            p=[cj*fxy(f,1)-sj*fxy(f,2), sj*fxy(f,1)+cj*fxy(f,2)];
            ra=[pa(:,1)-p(1), pa(:,2)-p(2)];
            rb=[pb(:,1)-p(1), pb(:,2)-p(2)];
            cr=ra(:,1).*rb(:,2)-ra(:,2).*rb(:,1);
            dp=ra(:,1).*rb(:,1)+ra(:,2).*rb(:,2);
            F=F+(Itot*fw(f)/(2*pi))*atan2(cr,dp);
        end
    end
end
info=struct('activeCoilRegions',nSrc,'imageCopies',rep);
end
