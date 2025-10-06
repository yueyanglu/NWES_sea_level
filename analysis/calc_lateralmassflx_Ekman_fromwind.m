% 
% Calc the vertically-int mass flux due to Ekman velocity directly from
% surface wind stress.
%   M_e = - 1/f (k X tau), See Vallis (page 204)
% -> Mu = 1/f tau_y 
%    Mv = -1/f tau_x
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%% read grid and depth
grid_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/topo/';
jj = 951:1500;
ii = 901:1400;
read_HYCOM_griddep;
kk = 1:kdm;
g = 9.806;
scp2 = pscx.*pscy;
island = isnan(depth);
% mask u and v around land. 
ds_mask = load('data/ATLg0.08_landmask_uv.mat');
islandu = ds_mask.islandu(jj,ii);
islandv = ds_mask.islandv(jj,ii);

% times
% yr_s = 2013;
% [day_s, day_e, dt] = deal(1, 365*5+1, 1); % [d]
yr_s = 2020;
[day_s, day_e, dt] = deal(1, 366, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% -------- for wind
wind_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/wind_daymn/';
fnmE_template = 'tauewd_YYYM_daymn.a'; % zonal comp, data is saved in monthly file
fnmN_template = 'taunwd_YYYM_daymn.a'; % merid comp

%  save
save_dir = [homedir '/work_SL/data/lateral_massflx_Ekman_fromwind/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end
confg_fnm = [save_dir 'confg.mat'];
save(confg_fnm,'jj','ii','kk','*_dir','yr_s','t_al');

%%

for it = 1:nt
    
    dtime = dtime_al(it);

    %----- file name for saving
    savename = [save_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    % if already exist, skip the iteration
    if exist(savename,'file')
        fprintf(1,'\nFile already exists, SKIP: %s\n\n',savename);
        continue
    end

    %------ read wind
    fnmE = replace(fnmE_template,{'YYY','M'},...
        {num2str(year(dtime)-1900),char('a'+month(dtime)-1)});
    fnmE_ful = [wind_dir fnmE];
    fnmN = replace(fnmN_template,{'YYY','M'},...
        {num2str(year(dtime)-1900),char('a'+month(dtime)-1)});
    fnmN_ful = [wind_dir fnmN];
    fprintf('Reading wind from: %s...\n',fnmN_ful);
    %
    n2d_wnd = eomday(year(dtime),month(dtime)); % numer of days in current mon/year
    varid = day(dtime,'dayofmon'); % day of month
    taux = sub_var2(fnmE_ful,[jdm idm],n2d_wnd,varid,jj,ii); %N/m2 = kg/m/s^2
    tauy = sub_var2(fnmN_ful,[jdm idm],n2d_wnd,varid,jj,ii); 
    
    % vert-int mass flx sum(u*rho*h) [kg/m/s]
    [taux_p,tauy_p] = uv2p_hycom(taux,tauy);
    [~, taux_v] = p2uv_hycom(taux_p);
    [tauy_u, ~] = p2uv_hycom(tauy_p);
    fu = coriolisf(ulat);
    fv = coriolisf(vlat);
    uhrho_zsum = 1./fu .* tauy_u;
    vhrho_zsum = -1./fv .* taux_v;
    %
    uhrho_zsum(islandu) = 0;
    vhrho_zsum(islandv) = 0;

    % lateral mass flx div [uh*rho*L / L2] = [kg/m2/s]
    div_uEk = calc_div_hycom(uhrho_zsum,vhrho_zsum,vscx,uscy,scp2,1);
    % find(island ~= isnan(div_uEk)) should be empty

    %------ save
    fprintf('Saving terms to %s...\n',savename);
    save(savename,'div_uEk','*_zsum');
end

%% plot
%{
fnm_other = ['lateral_massflx_Ekman/terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
ds = load(fnm_other);

% figure
% plot_field_model2(uhrho_zsum,ulon,ulat,'lambert','balance')
% colorbar
% clim([-1 1]*5e3)
% % 
% figure
% plot_field_model2(ds.uhrho_zsum,ulon,ulat,'lambert','balance')
% colorbar
% clim([-1 1]*5e3)

figure
plot_field_model2(div_uEk,plon,plat,'lambert','balance')
colorbar
clim([-1 1]*5e-2)
% m_gshhs_l('patch',[.8 .8 .8]);
figure
plot_field_model2(ds.div_uEk,plon,plat,'lambert','balance')
colorbar
clim([-1 1]*5e-2)
%}

