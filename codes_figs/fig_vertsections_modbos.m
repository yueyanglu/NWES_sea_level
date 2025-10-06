% 
% See comp_vertsections_modobs.m
% 
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));
%%
grid_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/topo/';
jj = 1201:1300;
ii = 901:1200;
read_HYCOM_griddep;
kk = 1:kdm;
g = 9.806;
plon = plon - 360; % deg E [-180, 180]
nk = length(kk);
[nj, ni] = deal(length(jj),length(ii));

% filename of observ data (Fraser et al. 2022)
obsv_fnm = [homedir '/work_SL/data/mean_LADCP_data.mat'];
ds_obsv = load(obsv_fnm); % mean_EEL_V (EELsta.reflon, z_grid)
savefnm = [homedir '/work_SL/data/vertsec_v_mod.mat'];
load(savefnm)

%% select cross section (zonal section with small meridional range)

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

%% plot x-z section

x2d = repmat(plon(jrec_e,ii_rec),[nk 1])'; % ni-nk
depth_layerbot = cumsum(h2d_mod,2);

x1 = 0.1; y1 = 0.55; w1 = 0.77; h1 = .4;
x2 = x1; y2 = y1-h1-0.05; w2 = w1; h2 = h1;
pos1 = [x1 y1 w1 h1];
pos2 = [x2 y2 w2 h2];

ylims = [0 2500];
clims = [-1 1]*15;

figure
x1d_obs = ds_obsv.EELsta.reflon(1:55); % 69 (stations)
z1d = ds_obsv.z_grid; % 549
f2d = nanmean(ds_obsv.EEL_V(1:55,:,:),3)'*1e2;
% 
subplot('Position',pos1);
hold on;
xm = x2d(:,1)';
xfill = [xm xm(end:-1:1) xm(1)];
z = depth_layerbot(:,end)';
zfill = max(0,[z max(2500,z) z(1)]);
% hf = fill(xfill,zfill,'k'); set(hf,'facecolor',ones(1,3)/1.5,'EdgeColor','none');
hold on
contourf(x1d_obs,z1d,f2d,'LineStyle','none')
ax = gca; 
ax.YDir = 'reverse';
ax.XLim = [-13.5 -9];
ax.YLim = ylims;
ax.XTickLabel = '';
ylabel('depth [m]')
cmocean('balance',12)
% cb = colorbar;
% ylabel(cb,'v [cm s^{-1}]');
caxis(clims)

% -------- plot model
% 
subplot('Position',pos2);
h = pcolor(x2d,depth_layerbot,v2d_mod*1e2); %shading flat
set(h,'EdgeColor','none'); 
ax = gca; 
ax.YDir = 'reverse';
ax.XLim = [-13.5 -9];
ax.YLim = ylims;
cmocean('balance',12)
cb = colorbar;
cb.Position = [0.9    0.2    0.02  0.6];
ylabel(cb,'v [cm s^{-1}]');
caxis(clims)
xlabel('lon (\circ{E})')
ylabel('depth [m]')
hold on
[C, h] = contour(x2d,depth_layerbot,pd2d_mod);
hold on; clabel(C,h, [27:.2:27.8], 'Color','k')

xm = x2d(:,1)';
xfill = [xm xm(end:-1:1) xm(1)];
z = depth_layerbot(:,end)';
zfill = max(0,[z max(2500,z) z(1)]);
hold on;
hf = fill(xfill,zfill,'k'); set(hf,'facecolor',ones(1,3)/1.5,'EdgeColor','none');

AddLetters2Plots(gcf, {'a)', 'b)'}, 'HShift', 0, 'VShift', 0.3, ...
    'Direction', 'TopDown','FontWeight', 'normal', 'FontSize',14)

set(gcf,'PaperPositionMode','auto');
savefnm = [homedir '/work_SL/figures/fig_vertsec_vel_modobs.png'];
% exportgraphics(gcf,savefnm,'ContentType','image','Resolution',600)
