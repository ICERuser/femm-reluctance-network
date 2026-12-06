function result = run_mec_angle_sweep(mec, rotorAngles_deg, drive, opts)
%RUN_MEC_ANGLE_SWEEP Solve current-controlled MEC over rotor mechanical angle.
% drive may contain id_A/iq_A/polePairs/theta0_deg OR phaseCurrents_A OR
% circuitCurrents_A, plus windingTurnsScale and phaseCircuitNames.
% For dq operation id/iq are peak values; theta0_deg='auto' (default)
% aligns the dq frame with the rotor (mec_dq_theta0).
%
% Each point is warm-started from the previous solution. Torque is
% Arkkio's Maxwell stress. Flux linkages are per modelled sector (multiply
% by sectorRepeatCount for the full machine if the coils of all sectors are
% in series), for windingTurnsScale turns per FEMM block-label turn.
%
% Rotor angles that are whole multiples of the sliding-ring pitch
% (180/2250 = 0.08 deg for motor.fem) give one-to-one rotor/stator links;
% other angles use linear permeance interpolation.
if nargin<3 || isempty(drive), drive=struct(); end
if nargin<4 || isempty(opts), opts=struct(); end
if ~isfield(opts,'verbose'), opts.verbose=false; end
if ~isfield(opts,'maxNonlinearIterations'), opts.maxNonlinearIterations=80; end
if ~isfield(opts,'computeTorque'), opts.computeTorque=true; end
warmStart=true; if isfield(opts,'warmStart'), warmStart=opts.warmStart; end
phaseNames={'Circs0','Circs1','Circs2'};
if isfield(drive,'phaseCircuitNames') && ~isempty(drive.phaseCircuitNames), phaseNames=drive.phaseCircuitNames; end
angles=rotorAngles_deg(:); n=numel(angles);
T=nan(n,1); conv=false(n,1); its=zeros(n,1);
Ia=zeros(n,1); Ib=zeros(n,1); Ic=zeros(n,1);
stress=nan(n,1); energy=nan(n,1); windingMMF=nan(n,1); psi=nan(n,3); theta0=nan(n,1);
gapBins=360; if isfield(opts,'gapBins'), gapBins=opts.gapBins; end
gapTheta=((1:gapBins)'-0.5)*(180/gapBins); gapBr=nan(n,gapBins); gapBt=nan(n,gapBins);
Bwarm=[];
for k=1:n
    cmd=drive; cmd.rotorAngle_deg=angles(k);
    [mecK,exc]=prepare_mec_operating_point(mec,cmd);
    so=opts;
    if warmStart && ~isempty(Bwarm), so.initialCellBown_T=Bwarm; end
    sol=solve_mesh_mec(mecK,so);
    Bwarm=sol.cellBown_T;
    T(k)=sol.torqueNm; conv(k)=sol.converged; its(k)=sol.iterations;
    Ia(k)=exc.phaseCurrents_A(1); Ib(k)=exc.phaseCurrents_A(2); Ic(k)=exc.phaseCurrents_A(3);
    theta0(k)=exc.theta0_deg;
    if isfield(sol.torqueData,'integralBrBt_dtheta_T2')
        stress(k)=sol.torqueData.integralBrBt_dtheta_T2;
    end
    energy(k)=sol.magneticEnergy_J_estimate;
    windingMMF(k)=max(abs(sol.branchMMF_winding_At));
    for p=1:3
        ci=find(strcmp(mec.model.circuitOrder,phaseNames{p}),1);
        if ~isempty(ci), psi(k,p)=sol.fluxLinkageCircuit_Wb(ci); end
    end
    [gapBr(k,:),gapBt(k,:)]=bin_airgap_B(sol.network,sol.cellBxy_T,gapBins);
    if opts.verbose
        fprintf('theta_m=%8.3f deg, Ia/Ib/Ic=%8.3f/%8.3f/%8.3f A, T=%10.5g Nm, conv=%d (%d it)\n', ...
            angles(k),Ia(k),Ib(k),Ic(k),T(k),conv(k),its(k));
    end
end
if any(~conv)
    warning('MEC:SweepNotConverged','%d sweep point(s) did not converge; inspect result.converged.',sum(~conv));
end
result=struct('rotorAngle_deg',angles,'phaseCurrents_A',[Ia Ib Ic], ...
    'torqueNm',T,'converged',conv,'iterations',its,'theta0_deg',theta0, ...
    'fluxLinkagePhase_Wb',psi,'phaseCircuitNames',{phaseNames}, ...
    'airgapStressIntegral_T2rad',stress,'magneticEnergy_J_estimate',energy, ...
    'maxWindingBranchMMF_At',windingMMF,'gapTheta_deg',gapTheta, ...
    'gapBr_T',gapBr,'gapBt_T',gapBt,'drive',drive,'solverOptions',opts);
if isfield(opts,'csvFile') && ~isempty(opts.csvFile)
    fid=fopen(opts.csvFile,'w');
    if fid<0, error('Could not open CSV output: %s',opts.csvFile); end
    fprintf(fid,'rotorAngle_deg,Ia_A,Ib_A,Ic_A,torqueNm,converged,iterations,magneticEnergy_J,maxWindingMMF_At,psiA_Wb,psiB_Wb,psiC_Wb\n');
    for k=1:n
        fprintf(fid,'%.9g,%.9g,%.9g,%.9g,%.12g,%d,%d,%.12g,%.12g,%.12g,%.12g,%.12g\n', ...
            angles(k),Ia(k),Ib(k),Ic(k),T(k),conv(k),its(k),energy(k),windingMMF(k),psi(k,1),psi(k,2),psi(k,3));
    end
    fclose(fid);
end
if isfield(opts,'gapBCsvFile') && ~isempty(opts.gapBCsvFile)
    fid=fopen(opts.gapBCsvFile,'w');
    if fid<0, error('Could not open gap-B CSV output: %s',opts.gapBCsvFile); end
    fprintf(fid,'rotorAngle_deg,thetaGap_deg,Br_T,Bt_T\n');
    for k=1:n
        for j=1:gapBins
            fprintf(fid,'%.9g,%.9g,%.12g,%.12g\n',angles(k),gapTheta(j),gapBr(k,j),gapBt(k,j));
        end
    end
    fclose(fid);
end
end

function [br,bt]=bin_airgap_B(N,B,nBins)
% Area-weighted angular bins over the stator-side Airgap annulus (stator
% frame). FEMM is sampled at the annulus mid-radius by femm_reference_sweep.lua.
mask=N.torqueAirgapCellMask(:); xy=N.cellCentroids(mask,:); B=B(mask,:); A=N.cellArea(mask);
th=mod(atan2d(xy(:,2),xy(:,1)),180);
Br=B(:,1).*cosd(th)+B(:,2).*sind(th);
Bt=-B(:,1).*sind(th)+B(:,2).*cosd(th);
ib=floor(th/180*nBins)+1; ib=max(1,min(nBins,ib));
wa=accumarray(ib,A,[nBins 1]);
br=nan(nBins,1); bt=nan(nBins,1); ok=wa>0;
sBr=accumarray(ib,A.*Br,[nBins 1]); sBt=accumarray(ib,A.*Bt,[nBins 1]);
br(ok)=sBr(ok)./wa(ok); bt(ok)=sBt(ok)./wa(ok);
valid=find(ok);
if numel(valid)>=2 && any(~ok)
    theta=((1:nBins)'-0.5)*(180/nBins); miss=~ok;
    br(miss)=interp1([theta(valid)-180;theta(valid);theta(valid)+180], ...
        [br(valid);br(valid);br(valid)],theta(miss),'linear');
    bt(miss)=interp1([theta(valid)-180;theta(valid);theta(valid)+180], ...
        [bt(valid);bt(valid);bt(valid)],theta(miss),'linear');
end
end
