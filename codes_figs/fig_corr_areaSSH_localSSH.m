% 
% Calc the point-wise correlation btw area-mean SSH and local SSH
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

savefnm = [homedir '/work_SL/data_129/isobath200m/corr_localSSH_NWES_des_obs.mat']; 
ds_obs = load(savefnm);

savefnm = [homedir '/work_SL/data_129/isobath200m/corr_localSSH_NWES_des_mod.mat']; 
ds_mod = load(savefnm);

%% plot corr for both obsv and model

cw = load('/home/xbxu/matlab/misc/cworld.dat');

xlims_plt = [-25 14];
ylims_plt = [43 65];

clims = [0 1]*1;

figure
[ha, pos] = tight_subplot(1,2,[.05 .04],[.08 .05],[.06 .1]);
axes(ha(1))
hd = pcolor(ds_obs.lon_obs,ds_obs.lat_obs,ds_obs.corr2d); hd.LineStyle = 'none';
% plot_field_model2(corr2d_obs,lon_obs,lat_obs,'Equidistant Cylindrical','balance')
axis square
clim(clims)
cmocean('balance',10,'pivot',0)
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
hold on; contour(plon-360,plat,depth,[1800 1800],'--k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
text(7,46, '(a)','Fontsize',14,'horizontalAlignment','left');
hold on; plot(cw(:,1),cw(:,2),'-k');

axes(ha(2))
% plot_field_model2(corr2d,plon,plat,'Equidistant Cylindrical','balance')
hd = pcolor(plon-360,plat,ds_mod.corr2d); hd.LineStyle = 'none';
axis square
clim(clims)
cmocean('balance',10,'pivot',0)
cb = colorbar;
cb.Ticks = [clims(1):0.2:clims(2)];
cb.Position = [0.92    0.25    0.02    0.53];
hold on; contour(plon-360,plat,depth,[200 200],'-k','linewidth',1)
hold on; contour(plon-360,plat,depth,[1800 1800],'--k','linewidth',1)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt,'yticklabel','')
text(7,46, '(b)','Fontsize',14,'horizontalAlignment','left');
hold on; plot(cw(:,1),cw(:,2),'-k');

set(gcf,'PaperPositionMode','auto');
fnm = [homedir '/work_SL/figures/fig_corr_arealocalSSH.png'];
% exportgraphics(gcf,fnm,'ContentType','image','Resolution',600)
