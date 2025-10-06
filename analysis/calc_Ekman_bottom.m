% 
% Calc the bottom stress and associated mass transport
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
onesarry = ones(size(pscx));
nk = length(kk);
scp2 = pscx.*pscy;
island = isnan(depth);
% mask u and v around land. 
ds_mask = load('data/ATLg0.08_landmask_uv.mat');
islandu = ds_mask.islandu(jj,ii);
islandv = ds_mask.islandv(jj,ii);

% times
% yr_s = 2013;
% [day_s, day_e, dt] = deal(1, 365*5+1, 1); % [d]
yr_s = 2018;
[day_s, day_e, dt] = deal(1, 365*3+1, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]
oneta = 1e-2; % m

% data dir and var name
data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
n3d = 7;
[varid_thck, ~] = varnm2num_3d('thknss');
[varid_rho, ~] = varnm2num_3d('density');
[varid_u, ~] = varnm2num_3d('u-vel');
[varid_v, ~] = varnm2num_3d('v-vel');

%  save
save_dir = [homedir '/work_SL/data/Ekman_bottom/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end
confg_fnm = [save_dir 'confg.mat'];
save(confg_fnm,'jj','ii','kk','*_dir','yr_s','t_al');

%% 
% bottom stress: https://mom6.readthedocs.io/en/main/api/generated/pages/Vertical_Viscosity.html#vertical-viscosity
% tau = drag * vel [m^2/s^2]
% drag = Cb * (|vel| + cbar)
cbar = 0.05; % rms flow speed (m/s) for linear bottom friction
cb = 1.0e-3; % coefficient of quadratic bottom friction
hbbl = 10; % bottom boundary layer thickness [m]

for it = 1:nt

    dtime = dtime_al(it);

    %---- save
    savefnm = [save_dir 'terms_' num2str(year(dtime),'%04d') '_' ...
        num2str(day(dtime,'dayofyear'),'%03d') '.mat'];
    if exist(savefnm,'file')
        fprintf('\nFile exists, so skip: %s...\n',savefnm);
        continue
    end
    
    %------ read 
    dtime = dtime_al(it);
    fnm = replace(fnm_template,{'yyyy','ddd'},...
        {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
    folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
        char('a'+month(dtime)-1), '/');
    fnm_ful = [data_dir folder_yrmon fnm];
    fprintf('Reading data from %s...\n',fnm_ful);
    if year(dtime) >= 2020 && month(dtime) >= 5
        [~, n2d] = varnm2num_2d_new('srfhgt');
    else
        n2d = 18;
    end
    u3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_u,jj,ii,kk);
    v3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_v,jj,ii,kk);
    h3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_thck,jj,ii,kk) / (1000*g);
    rho3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_rho,jj,ii,kk) + 1000;
%     a = u3d(:); a(isnan(a)) = []; sort(a,'descend')

    [u3d_p,v3d_p] = deal(zeros(size(u3d)));
    for ik = 1:nk
        [u3d_p(:,:,ik),v3d_p(:,:,ik)] = uv2p_hycom(u3d(:,:,ik),v3d(:,:,ik));
    end
    % a = u3d_p(:); a(isnan(a)) = []; sort(a,'descend')
    % elimenate vel of very thin layers
    u3d_p(abs(u3d_p)>10) = 0; %  [a,id] = max(v3d_p,[],'all'); [j i k] = ind2sub([550 500 nk],id)
    v3d_p(abs(v3d_p)>10) = 0; % squeeze(u3d(355,236,:))

    %------ find the bottom-most 10m layers
    hcum_botup = flip(cumsum(h3d,3,'reverse'),3);
    isthickner10m = hcum_botup>=hbbl;
    [~, idk_rev] = max(isthickner10m ~= 0, [], 3);
    idk_bot1st = nk-idk_rev+1;% idk_bot1st:nk
    ifshallow = sum(h3d,3)<hbbl;
    idk_bot1st(ifshallow) = 1;
    % squeeze(isthickner10m(286,461,:))

    %----- calc the h-weighed averaged velocity in the bottom layers
    [hsum_bot,hsum_botm1,ubot_p,vbot_p,rhobot] = deal(zeros(size(idk_bot1st)));
    for i = 1:length(ii) % 236 188
        for j = 1:length(jj) % 355 453
            h1d_bot = squeeze(h3d(j,i,idk_bot1st(j,i):nk));
            u1d_bot = squeeze(u3d_p(j,i,idk_bot1st(j,i):nk));
            v1d_bot = squeeze(v3d_p(j,i,idk_bot1st(j,i):nk));
            rho1d_bot = squeeze(rho3d(j,i,idk_bot1st(j,i):nk));
            %
            hsum_botm1(j,i) = sum(h1d_bot(2:end));
            hsum_bot(j,i) = sum(h1d_bot); % must >=10 % [j i] = ind2sub([550 500],253286)
%             frac1d = [(hbbl-hsum_botm1(j,i)) / hbbl; ones(length(h1d_bot)-1,1)];
            h1d_bot_cor = [hbbl-hsum_botm1(j,i); h1d_bot(2:end)];
            
            %----- bottom vel [m/s]
            ubot_p(j,i) = sum(h1d_bot_cor.*u1d_bot) ./ hbbl;
            % [mas id] = max(ubot_p,[],'all'); [j i] = ind2sub([550 500],id)
            vbot_p(j,i) = sum(h1d_bot_cor.*v1d_bot) ./ hbbl;
            %
            rhobot(j,i) = sum(h1d_bot_cor.*rho1d_bot) ./ hbbl;
        end
    end

    % ----- drag = Cb * (|v| + c.bar) [m/s]
    vmag = sqrt(ubot_p.^2 + vbot_p.^2);
    drag = cb * (vmag + cbar);
    % a = vmag(:); a(isnan(a)) = []; sort(a,'descend')
    % bottom stress: tau = drag*vel [m^2/s^2] or = drag*rho*vel [kg/m/s^2]
    [taux_nor_p,tauy_nor_p] = deal(drag.*ubot_p, drag.*vbot_p);
    [taux_p,tauy_p] = deal(drag.*ubot_p.*rhobot, drag.*vbot_p.*rhobot);
    
    %----- calc mass flux due to bottom Ekman transport
    fu = coriolisf(ulat);
    fv = coriolisf(vlat);
    [~, taux_v] = p2uv_hycom(taux_p); [tauy_u, ~] = p2uv_hycom(tauy_p);
    [~, taux_nor_v] = p2uv_hycom(taux_nor_p); [tauy_nor_u, ~] = p2uv_hycom(tauy_nor_p);
    
    % M = 1/f X tau [kg/m/s]
    uhrho_zsum = -1./fu .* tauy_u;
    vhrho_zsum = 1./fv .* taux_v;
    % vol transp [m2/s]
    uh_zsum = -1./fu .* tauy_nor_u;
    vh_zsum = 1./fv .* taux_nor_v;
    %
    uhrho_zsum(islandu) = 0;
    vhrho_zsum(islandv) = 0;
    uh_zsum(islandu) = 0;
    vh_zsum(islandv) = 0;
    %
    % lateral mass flx div [kg/m2/s] 
    div_uEk = calc_div_hycom(uhrho_zsum,vhrho_zsum,vscx,uscy,scp2,1);
%     div_uEk_nor = calc_div_hycom(uh_zsum,vh_zsum,vscx,uscy,scp2,1); %m/s

    %------ save
    fprintf('Saving terms to %s...\n',savefnm);
    save(savefnm,'div_uEk*','*_zsum');
end

%% plot
%{
figure
plot_field_model2(uhrho_zsum,ulon,ulat,'lambert','balance')
colorbar
clim([-1 1]*5e3)
% 
figure
plot_field_model2(ds.uhrho_zsum,ulon,ulat,'lambert','balance')
colorbar
clim([-1 1]*5e3)
% 
figure
plot_field_model2(div_uEk,plon,plat,'lambert','balance')
colorbar
clim([-1 1]*5e-2)

figure
% pcolor(plon,plat,vmag); shading flat
pcolor(1:500,1:550,vmag); shading flat
cmocean('amp')
colorbar
clim([0 1]*1)
% m_gshhs_l('patch',[.8 .8 .8]);
%}
