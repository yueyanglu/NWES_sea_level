% 
% Spatial average the 10 d averaged fields
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%% read grid and depth
grid_dir = '~xbxu/hycom/ATLg0.08/topo/';
jj = 951:1500;
ii = 901:1400;
nj = length(jj);
ni = length(ii);
read_HYCOM_griddep;
g = 9.806;
f = coriolisf(plat);
[fu, fv] = deal(coriolisf(ulat), coriolisf(vlat));
onesp = ones(size(pscx));

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*5+1, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

dt_aver = 10; %[d]
nintv = floor(nt*dt/dt_aver); % how many 10-d interval do we have
ndata = dt_aver/dt; % how many data files to read within one 10-d interv

% ------ space aver
numj = 3; % num of grid points of half smooth window
numi = 3;
win_len = 7;
% 1/4 deg grid for saving the data; no need to be consistent with smoothing
ja = (numj+1):3:(nj-numj); nja = length(ja);
ia = (numi+1):3:(ni-numi); nia = length(ia);

% --- dir 
data_dir = [homedir '/work_SL/data/sshgeo_aver10d/'];
save_dir = [homedir '/work_SL/data/sshgeo_aver10d_7x7/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end

%% read

[mtke, ugeo_tm, vgeo_tm, ssh_tm, ssh2_tm] = deal(zeros(nja,nia));

for id_intv = 1:nintv

    %--- save fnm and load fnm
    dtime_s = dtime_al(dt_aver*(id_intv-1)+1);
    dtime_e = dtime_al(dt_aver*(id_intv-1)+ndata);
    %
    savename = [save_dir 'flds_' datestr(dtime_s,'yyyymmdd') ...
        '_' datestr(dtime_e,'yyyymmdd') '.mat'];
    % if already exist, skip the iteration
    if exist(savename,'file')
        fprintf(1,'File already exists, SKIP: %s\n\n',savename);
        continue
    end
    % 
    datafnm = [data_dir 'flds_' datestr(dtime_s,'yyyymmdd') ...
        '_' datestr(dtime_e,'yyyymmdd') '.mat'];
    fprintf('Reading field from: %s...\n',datafnm(end-50:end));
    ds = load(datafnm);
    % 
    ssh = smooth_geom_hycom(ds.ssh,onesp,win_len,win_len);
    ugeo = smooth_geom_hycom(ds.ugeo,onesp,win_len,win_len);
    vgeo = smooth_geom_hycom(ds.vgeo,onesp,win_len,win_len);

    %---- smooth and subsample
    ssha = ssh(ja,ia);
    ugeoa = ugeo(ja,ia);
    vgeoa = vgeo(ja,ia);

    save(savename,'ssha','ugeoa','vgeoa','ja','ia');

    %-------- time mean fields
    % ssh
    ssh_tm = ssha + ssh_tm;
    ssh2_tm = ssha.^2 + ssh2_tm;
    %
    [ump,vmp] = uv2p_hycom(ugeoa, vgeoa);
    ke = 0.5*(ump.^2+vmp.^2);
    ugeo_tm = ugeo_tm + ugeoa;
    vgeo_tm = vgeo_tm + vgeoa;
    %
    mtke = mtke + ke;
end

% ---- statis
ssh_tm = ssh_tm/nintv;
ssh2_tm = ssh2_tm/nintv;
ssh_std = sqrt(ssh2_tm - ssh_tm.^2);
% mtke
mtke = mtke/nintv;
% mke
[ump,vmp] = uv2p_hycom(ugeo_tm/nintv, vgeo_tm/nintv);
mke = 0.5*(ump.^2+vmp.^2);
% eke
eke = mtke - mke;

savename = [save_dir '/tstats_sshke.mat'];
save(savename,'ssh_tm','ssh_std','mtke','mke','eke','nintv','ja','ia','id_intv');

%% plot

figure
pcolor(plon,plat,ds.ssh); shading flat
axis square
cmocean('balance')
caxis([-1 1]*1);
colorbar

figure
pcolor(plon,plat,ugeo); shading flat
axis square
cmocean('balance')
caxis([-1 1]*0.1);
colorbar

figure
pcolor(plon(ja,ia),plat(ja,ia),ugeoa); shading flat
axis square
cmocean('balance')
caxis([-1 1]*0.1);
colorbar

%% plot ke
fac = 1e4;% m2/s2 -> cm2/s2
xlims_plt = [-25 14];
ylims_plt = [43 65];
clims = [0 2e2];

savename = [save_dir '/tstats_sshke.mat'];
load(savename)

figure
pcolor(plon(ja,ia)-360,plat(ja,ia),eke*fac); shading flat
set(gca,'xlim',xlims_plt,'ylim',ylims_plt,'tickdir','out','yticklabel','')
axis square
cmocean('speed',20)
cb = colorbar;
cb.Title.String = 'cm^2/s^2';
cb.Position = [0.9    0.15    0.02  0.5];
caxis(clims);
