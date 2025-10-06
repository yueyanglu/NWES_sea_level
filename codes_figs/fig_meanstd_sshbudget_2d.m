% 
% Plot the 2D map of the mean and std of ssh budget terms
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
scp2 = pscx.*pscy;
g = 9.806;

% times
yr_s = 2013; % 2013
[day_s, day_e, dt] = deal(1, 365*5, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% dir of budget terms files
% terms_dir = [homedir '/work_SL/data/ssh_budgetterms_mass_lateryrs_oneta/'];
terms_dir = [homedir '/work_SL/data/ssh_budgetterms_mass_new/'];

% data dir and var name (for ssh)
data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
% !!!!!! from 2020e (May), 2 additional var exists: 'oneta' & 'wtrflx' !!!!!!
% n2d + 2 and var_id changes
[varid_ssh, ~] = varnm2num_2d('srfhgt');

%% read 

[ssh_t, dconv_t, dsteric_t] = deal(zeros(length(jj),length(ii),nt));

for it = 1:nt
    %------ filename
    dtime = dtime_al(it);
    fnm = [terms_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    fprintf('Reading files from %s...\n',fnm);
    ds = load(fnm);

    % ssh 
    fnm2 = replace(fnm_template,{'yyyy','ddd'},...
        {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
    folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
        char('a'+month(dtime)-1), '/');
    fnm_ful = [data_dir folder_yrmon fnm2];
    if year(dtime) >= 2020 && month(dtime) >= 5
        [varid_ssh, n2d] = varnm2num_2d_new('srfhgt');
    else
        n2d = 18;
    end
    ssh_orig = sub_var2(fnm_ful,[jdm idm],n2d,varid_ssh,jj,ii)/g; % m
    fprintf('Reading data from %s...\n',fnm_ful);

    %--------------- terms averaged in different regs ---------------
    ssh_t(:,:,it) = ssh_orig * 1e2; % cm
    
    %----- budget terms
    rho0 = ds.rho_zmean;
    % contribution from lateral conv term [cm/s]
    dconv_t(:,:,it) = ds.conv_Urho./rho0 *1e2;
    dsteric_t(:,:,it) = - ds.D .* ds.drho_zmean_dt ./ rho0 *1e2;
end

% time int [cm]
lateral_t = cumsum(dconv_t*dt*86400, 3);
steric_t = cumsum(dsteric_t*dt*86400, 3);

% time mena and std: ssh_t, 
ssh_m = mean(ssh_t, 3);
ssh_std = std(ssh_t, 0, 3);
lateral_m = mean(lateral_t, 3);
lateral_std = std(lateral_t, 0, 3);
steric_m = mean(steric_t, 3);
steric_std = std(steric_t, 0, 3);

% 
savefnm = [homedir '/work_SL/data/ssh_budgetterms_mass_new_meanstd.mat'];
save(savefnm,'*_m','*_std','t_al','nt','dtime_al','terms_dir','data_dir')

%% plot 2d 

win_len = 25; % num of grid points

savefnm = [homedir '/work_SL/data/ssh_budgetterms_mass_new_meanstd.mat'];
load(savefnm)
% lateral_m = smooth_geom_hycom(lateral_m,scp2,win_len,win_len);
% lateral_std = smooth_geom_hycom(lateral_std,scp2,win_len,win_len);
lateral_m = ssh_m - steric_m;
% lateral_std = smooth_geom_hycom(lateral_std,scp2,win_len,win_len);


xlims_plt = [-25 14];
ylims_plt = [43 66];

figure
ha = tight_subplot(2,3,[.01 .06],[.05 .05],[.08 .02]);
% ----- SSH
axes(ha(1))
plot_field_model2(ssh_m,plon,plat,'Equidistant Cylindrical','balance')
clim([-50 10])
cmocean('balance','pivot',0)
cb = colorbar;
cb.Title.String = 'cm';
hold on
m_contour(plon,plat,depth,[200 200],'-k','linewidth',1)
% 
axes(ha(4))
plot_field_model2(ssh_std,plon,plat,'Equidistant Cylindrical','balance')
clim([0 40])
cmocean('amp')
cb = colorbar;
cb.Title.String = 'cm';
hold on
m_contour(plon,plat,depth,[200 200],'-k','linewidth',1)
% ----- steric 
axes(ha(2))
plot_field_model2(steric_m,plon,plat,'Equidistant Cylindrical','balance')
clim([-50 10])
cmocean('balance','pivot',0)
cb = colorbar;
cb.Title.String = 'cm';
hold on
m_contour(plon,plat,depth,[200 200],'-k','linewidth',1)
% 
axes(ha(5))
plot_field_model2(steric_std,plon,plat,'Equidistant Cylindrical','balance')
clim([0 40])
cmocean('amp')
cb = colorbar;
cb.Title.String = 'cm';
hold on
m_contour(plon,plat,depth,[200 200],'-k','linewidth',1)
% ----- lateral 
axes(ha(3))
plot_field_model2(lateral_m,plon,plat,'Equidistant Cylindrical','balance')
clim([-50 10])
cmocean('balance','pivot',0)
cb = colorbar;
cb.Title.String = 'cm';
hold on
m_contour(plon,plat,depth,[200 200],'-k','linewidth',1)

axes(ha(6))
plot_field_model2(lateral_std,plon,plat,'Equidistant Cylindrical','balance')
clim([0 100])
cmocean('amp')
cb = colorbar;
cb.Title.String = 'cm';
hold on
m_contour(plon,plat,depth,[200 200],'-k','linewidth',1)


% fignm = [homedir '/work_SL/figures/fig_meanstd_sshbudget.png'];
% exportgraphics(gcf,fignm,'ContentType','image','Resolution',600)

%% 
hd = pcolor(plon-360,plat,ssh_m); hd.LineStyle = 'none';
clim([-50 10])
cmocean('balance','pivot',0)
cb = colorbar;
cb.Title.String = 'cm';
hold on
contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
set(gca,'xlim',xlims_plt,'ylim',ylims_plt,'tickdir','out')