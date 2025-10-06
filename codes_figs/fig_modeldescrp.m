% 
% Select the shelf region based on isobath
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
plon = plon - 360; % deg E [-180, 180]

load([homedir '/work_SL/data/isobath200m/ids_isobath200m.mat'])

% --- coast line
cw = load('/home/xbxu/matlab/misc/cworld.dat');

%%  select cross section (zonal section with small meridional range) --------
[lon_loc1, lat_loc1] = deal(-13.5, 57.5);
[lon_loc2, lat_loc2] = deal(-9, 57.5);

% ------ for model
id_cen = find(abs(plon(:) + 11.1)<0.03 & abs(plat(:) - 57.5)<0.03);
[j_cen, i_cen] = ind2sub(size(plon), id_cen);
% 
plat1d = plat(:,i_cen); % westmost lat line
[~,jrec_s] = min(abs(plat1d - lat_loc1)); [~,jrec_e] = min(abs(plat1d - lat_loc2)); 
jj_rec = jrec_s:jrec_e;
plon1d = plon(j_cen,:); % southmost lon line
[~,irec_s] = min(abs(plon1d - lon_loc1)); [~,irec_e] = min(abs(plon1d - lon_loc2));
ii_rec = irec_s:irec_e;

%% plot for paper

xlims_plt = [-25 14];
ylims_plt = [43 65];

figure
hd = pcolor(plon,plat,depth); hd.LineStyle = 'none';
axis square
hold on
scatter(plon(ids_200m(1:6:end))-360,plat(ids_200m(1:6:end)),1,'k.')
hold on; contour(plon,plat,depth,[200 200],'-k','linewidth',2)
hold on; contour(plon,plat,depth,[1800 1800],'--k','linewidth',1.5)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
cmocean('deep',20)
colorbar
clim([0 5000])

hold on; plot(plon(jrec_s,ii_rec),plat(jrec_s,ii_rec),'m.','MarkerSize',4) % S line
hold on; scatter(plon(ids_200m(1:2:end)),plat(ids_200m(1:2:end)),1,'k.')
hold on; plot(cw(:,1),cw(:,2),'-k');

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_bathy_isobath200m.png'];
exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)
% savefnm = [homedir '/work_SL/figures/fig_bathy_isobath200m'];
% export_fig(savefnm,'-png','-m1.5','-painters',1);

%%  small boundaries at southern and eastern of NWES
[lon_loc1, lat_loc1] = deal(-2.1, 45);
[lon_loc2, lat_loc2] = deal(-1, 45);

% ------ south
id_cen = find(abs(plon(:) + 3)<0.05 & abs(plat(:) - 45)<0.05);
id_cen = id_cen(2);
[j_cen, i_cen] = ind2sub(size(plon), id_cen);
% 
plat1d = plat(:,i_cen); % westmost lat line
[~,jrec_s2] = min(abs(plat1d - lat_loc1)); [~,jrec_e] = min(abs(plat1d - lat_loc2)); 
jj_rec2 = jrec_s2:jrec_e;
plon1d = plon(j_cen,:); % southmost lon line
[~,irec_s2] = min(abs(plon1d - lon_loc1)); [~,irec_e] = min(abs(plon1d - lon_loc2));
ii_rec2 = irec_s2:irec_e;

% -------- east
[lon_loc1, lat_loc1] = deal(8, 57.25);
[lon_loc2, lat_loc2] = deal(8, 57.8);
id_cen = find(abs(plon(:) - 8)<0.05 & abs(plat(:) - 57)<0.05);
id_cen = id_cen(2);
[j_cen, i_cen] = ind2sub(size(plon), id_cen);
% 
plat1d = plat(:,i_cen); % westmost lat line
[~,jrec_s3] = min(abs(plat1d - lat_loc1)); [~,jrec_e] = min(abs(plat1d - lat_loc2)); 
jj_rec3 = jrec_s3:jrec_e;
plon1d = plon(j_cen,:); % southmost lon line
[~,irec_s3] = min(abs(plon1d - lon_loc1)); [~,irec_e] = min(abs(plon1d - lon_loc2));
ii_rec3 = irec_s3 + 10;

%% plot new

xlims_plt = [-25 14];
ylims_plt = [43 65];

figure
hd = pcolor(plon,plat,depth); hd.LineStyle = 'none';
axis square
hold on
hold on; contour(plon,plat,depth,[200 200],'-k','linewidth',2)
% hold on; contour(plon,plat,depth,[1800 1800],'--k','linewidth',1.5)
set(gca,'tickdir','out','linewidth',1,'xlim',xlims_plt,'ylim',ylims_plt)
cmocean('deep',20)
colorbar
clim([0 5000])

% hold on; plot(plon(jrec_s,ii_rec),plat(jrec_s,ii_rec),'m.','MarkerSize',4) % S line
hold on; plot(plon(jrec_s2,ii_rec2),plat(jrec_s2,ii_rec2),'b.','MarkerSize',6) % S line
hold on; plot(plon(jj_rec3,ii_rec3),plat(jj_rec3,ii_rec3),'b.','MarkerSize',6) % S line
% hold on; scatter(plon(ids_200m(1:2:end)),plat(ids_200m(1:2:end)),1,'k.')
hold on; plot(cw(:,1),cw(:,2),'-k');

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_bathy_isobath200m.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)

% savefnm = [homedir '/work_SL/figures/fig_bathy_isobath200m'];
% export_fig(savefnm,'-png','-m1.5','-painters',1);

