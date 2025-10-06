% 
% Calc the 10-d averaged fields of SSH, and calc geo
% 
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

% data dir and var name
data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
n2d = 18;
[varid_ssh, ~] = varnm2num_2d('srfhgt');

% --- dir 
save_dir = [homedir '/work_SL/data/sshgeo_aver10d/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end

%% statis for average

% ------ 1. time aver
dt_aver = 10; %[d]
nintv = floor(nt*dt/dt_aver); % how many 10-d interval do we have
ndata = dt_aver/dt; % how many data files to read within one 10-d interv

%% read and aver

% ---- for each 10-d interval

for id_intv = 1:nintv
    
    [ssh, ugeo, vgeo] = deal(zeros(size(plon)));
    %------ 
    fprintf('\nDoing 10d-interval: %d out of %d...\n',id_intv,nintv);
    
    %--- save fnm
    dtime_s = dtime_al(dt_aver*(id_intv-1)+1);
    dtime_e = dtime_al(dt_aver*(id_intv-1)+ndata);

    savename = [save_dir 'flds_' datestr(dtime_s,'yyyymmdd') ...
        '_' datestr(dtime_e,'yyyymmdd') '.mat'];
    % if already exist, skip the iteration
    if exist(savename,'file')
        fprintf(1,'File already exists, SKIP: %s\n\n',savename);
        continue
    end

    for iit = 1:ndata
        it_al = iit + dt_aver*(id_intv-1);
        dtime = dtime_al(it_al);

        fnm = replace(fnm_template,{'yyyy','ddd'},...
            {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
        folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
            char('a'+month(dtime)-1), '/');
        fnm_ful = [data_dir folder_yrmon fnm];
        fprintf('Reading field from: %s...\n',fnm_ful(end-33:end));
        ssh_temp = sub_var2(fnm_ful,[jdm idm],n2d,varid_ssh,jj,ii)/g; % m
        
        %---- calc surface geo
        p0 = ssh_temp*g; %  p-grid
        [u0, v0] = deal(nan(size(p0)));
        [dp0dx, dp0dy] = calc_GxGy_HYCOM(p0,onesp,depth,uscx,uscy,vscx,vscy,0);
        % u comp (on v grid)
        j = 1:nj-1;
        u0(j+1,:) = -dp0dy(j+1,:)./fv(j+1,:);
        % v
        i = 1:ni-1;
        v0(:,i+1) = dp0dx(:,i+1)./fu(:,i+1);
        % u/v averaged onto u/v grids
        [ugeo_temp, vgeo_temp] = deal(nan(size(u0)));
        ugeo_temp(1:end-1,2:end) = ( u0(1:end-1,1:end-1) + u0(2:end,1:end-1) ...
            + u0(2:end,2:end) + u0(2:end,1:end-1) ) / 4;
        vgeo_temp(2:end,1:end-1) = ( v0(1:end-1,1:end-1) + v0(2:end,1:end-1)...
            + v0(2:end,2:end) + v0(2:end,1:end-1) ) / 4;

%         ug = zeros(nj,ni); vg = ug; a = ssh;
%         j = 1:nj-1; j1 = j+1;
%         i = 1:ni-1; i1 = i+1;
%         ug(j1,:) = -(a(j1  ,:)-a(j,:))./(pscy(j,:)+pscy(j1,:))./(f(j,:)+f(j1,:))*400;
%         vg(:,i1) =  (a(:,i1  )-a(:,i))./(pscx(:,i)+pscx(:,i1))./(f(:,i)+f(:,i1))*400;
%         ug(2:nj-1,:) = (ug(2:nj-1,:)  +ug(3:nj,:))/2;
%         ug(1      ,:) = (ug(      2,:)*3-ug(3    ,:))/2;
%         ug(    nj,:) = (ug(  nj-1,:)*3-ug(nj-2,:))/2;
%         vg(:,2:ni-1) = (vg(:,2:ni-1)  +vg(:,3:ni))/2;
%         vg(:,1      ) = (vg(:,2      )*3-vg(:,3    ))/2;
%         vg(:,  ni  ) = (vg(:,  ni-1)*3-vg(:,ni-2))/2;
        
        %---- sum
        ssh = ssh + ssh_temp;
        ugeo = ugeo + ugeo_temp;
        vgeo = vgeo + vgeo_temp;
    end % 10 day

    ssh = ssh ./ ndata;
    ugeo = ugeo ./ ndata;
    vgeo = vgeo ./ ndata;

    %---- save
    save(savename,'ssh','ugeo','vgeo','dtime_s','dtime_e','ndata')
end


%% plot
figure
pcolor(plon,plat,ugeo_temp); shading flat
axis square
cmocean('balance')
caxis([-1 1]*5);
colorbar

figure
pcolor(plon,plat,ug); shading flat
axis square
cmocean('balance')
caxis([-1 1]*5);
colorbar

figure
pcolor(plon,plat,ug-ugeo_temp); shading flat
axis square
cmocean('balance')
caxis([-1 1]*5);
colorbar

