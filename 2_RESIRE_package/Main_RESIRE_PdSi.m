% Reconstruct Pd-Si from the projections and angles.
addpath('./src/')

RESIRE = RESIRE_reconstructor();
Path = '../1_Measured_data/PdSi/';
proj_part1 = importdata([Path 'proj_part1.mat']);
proj_part2 = importdata([Path 'proj_part2.mat']);
proj = cat(3,proj_part1,proj_part2);
save([Path 'proj.mat'],'proj');
RESIRE.filename_Projections = [Path 'proj.mat'];
RESIRE.filename_Angles = [Path 'angle1.mat'];
RESIRE.filename_Support = [Path 'support.mat'];
RESIRE.filename_InitialModel = '';
RESIRE.filename_Results = '';

RESIRE.numIterations = 200;
RESIRE.extenedobject = false;
RESIRE.obj_dimz = 1;
RESIRE.positivity = true;
RESIRE.method = 'FST';
RESIRE.oversamplingRatio_x = 4;
RESIRE.oversamplingRatio_y = 4;
RESIRE.oversamplingRatio_z = 4;
RESIRE.vector1 = [0 0 1];
RESIRE.vector2 = [0 1 0];
RESIRE.vector3 = [1 0 0];
RESIRE.step_size = 2;
RESIRE.sigma = 0;
RESIRE.griddingMethod = 1;
RESIRE.monitor_R = 1;
RESIRE.monitorR_loopLength = 10;
RESIRE.Plot_rec = 0;
RESIRE.dtype = 'single';
RESIRE = readFiles(RESIRE);
RESIRE = CheckPrepareData(RESIRE);
RESIRE = reconstruct_control(RESIRE);
Reconstruction = RESIRE.reconstruction;
if ~isfolder('./Output')
    mkdir('./Output');
end
save('./Output/PdSi_volume.mat','Reconstruction')