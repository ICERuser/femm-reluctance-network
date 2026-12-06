% EXPORT_MEC_NETWORK Export the MEC network and a no-load solution for plot_network.py.
% Writes ./data next to this script; then run: python plot_network.py
here = fileparts(mfilename('fullpath')); if isempty(here), here = pwd; end
addpath(fullfile(here, '..', '..', 'matlab'));
ex = fullfile(here, '..', '..', 'examples', 'motor');
opts=struct('verbose',false,'maxNonlinearIterations',80,'nonlinearTolerance',2e-4);
mec=extract_mesh_mec(fullfile(ex,'motor.fem'),fullfile(ex,'motor.ans'),opts); N=mec.network;
d=fullfile(here,'data'); if ~exist(d,'dir'), mkdir(d); end
dlmwrite(fullfile(d,'nodes.csv'),mec.mesh.nodes,'precision','%.10g');
dlmwrite(fullfile(d,'tri.csv'),mec.mesh.triangles,'precision','%d');
[mats,~,mi]=unique(N.cellMaterialName);
fid=fopen(fullfile(d,'mats.txt'),'w'); fprintf(fid,'%s\n',mats{:}); fclose(fid);
dlmwrite(fullfile(d,'cells.csv'),[N.cellCentroids N.cellCircumcenters mi N.cellIsRotorSide],'precision','%.10g');
for ang=[0 0.04]
    [m,~]=prepare_mec_operating_point(mec,struct('rotorAngle_deg',ang));
    s=solve_mesh_mec(m,opts); M=m.network;
    [~,~,~,~,useC]=mec_branch_reluctance(M,M.cellMuRInitial,M.mu0,'circumcenter');
    typ=zeros(M.branchCount,1); typ(M.branchIsPeriodic)=1; typ(M.branchIsSlidingInterface)=2;
    dlmwrite(fullfile(d,sprintf('branches_%g.csv',ang)), ...
        [M.branchCells typ useC s.branchFlux_Wb M.branchArea_m2 M.branchShiftB],'precision','%.10g');
end
disp('Network exported to ./data; run: python plot_network.py');
