function [theta0_deg, info] = mec_dq_theta0(mec, phaseNames, polePairs)
%MEC_DQ_THETA0 Electrical offset that aligns the dq frame with the rotor.
% The inverse Park transform used here assumes phase A's magnetic axis is
% at theta_e = 0 and the rotor d-axis is at theta_e = p*theta_m + theta0.
% This function finds:
%   theta_A  electrical angle of the phase-A MMF fundamental (positive current),
%            from the coil-side conductor distribution:
%            theta_axis = -arg( j * sum_s N_s*exp(-j*p*alpha_s) )
%   theta_d  electrical angle of the rotor N-pole (radial magnetisation
%            fundamental) at rotor angle 0
% and returns theta0 = theta_d - theta_A, so that id is on the d-axis and
% iq on the q-axis. It also checks the phase sequence.
if nargin<2 || isempty(phaseNames), phaseNames={'Circs0','Circs1','Circs2'}; end
if nargin<3 || isempty(polePairs), polePairs=10; end
N=mec.network; model=mec.model; p=polePairs;
ax=nan(1,3);
for k=1:3
    ci=find(strcmp(model.circuitOrder,phaseNames{k}),1);
    if isempty(ci), error('Phase circuit "%s" not found.',phaseNames{k}); end
    s=0;
    for q=1:numel(N.coilRegions)
        C=N.coilRegions(q);
        if C.circuitIndex~=ci, continue; end
        al=atan2(C.filamentXY(:,2),C.filamentXY(:,1));
        s=s+C.turns*sum(C.filamentWeight.*exp(-1i*p*al));
    end
    ax(k)=mod(-angle(1i*s)*180/pi,360);
end
pm=N.cellIsPM & N.cellIsRotorSide;
xy=N.cellCentroids(pm,:); th=atan2(xy(:,2),xy(:,1));
mr=N.cellMagnetization(pm,1).*cos(th)+N.cellMagnetization(pm,2).*sin(th);
Mh=sum(N.cellArea(pm).*N.cellHc_Apm(pm).*mr.*exp(-1i*p*th));
thetaD=mod(-angle(Mh)*180/pi,360);
theta0_deg=mod(thetaD-ax(1)+180,360)-180;
dBA=mod(ax(2)-ax(1),360); dCA=mod(ax(3)-ax(1),360);
positive=abs(dBA-120)<20 && abs(dCA-240)<20;
negative=abs(dBA-240)<20 && abs(dCA-120)<20;
if ~positive
    if negative
        warning('MEC:NegativeSequence','Phase order %s/%s/%s is a negative sequence; swap phases B and C.',phaseNames{:});
    else
        warning('MEC:UnbalancedAxes','Phase axes are not 120 electrical degrees apart (A=%.1f B=%.1f C=%.1f).',ax);
    end
end
info=struct('phaseAxis_eldeg',ax,'rotorDAxis_eldeg',thetaD,'theta0_deg',theta0_deg, ...
    'positiveSequence',positive,'polePairs',p);
end
