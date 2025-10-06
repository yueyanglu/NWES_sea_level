% 
% Calc the geostrophic current using the pressure gradient. The pressure is 
% obtained from density and layer thickness above
% 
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
onesp = ones(size(pscx));
scp2 = pscx.*pscy;

% 
thin = 1.e-3;
svref = 1.e-3; % specific volume reference, the inverse of the reference density (1e3)

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*2+170, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
n2d = 18;
n3d = 7;

[varid_ssh, ~] = varnm2num_2d('srfhgt');
[varid_u, ~] = varnm2num_3d('u-vel');
[varid_v, ~] = varnm2num_3d('v-vel');
[varid_thck, ~] = varnm2num_3d('thknss');
[varid_rho, ~] = varnm2num_3d('density');

% ------- set up z-levels on which pressure and geo vel are calc
% z-levels (in 5-m bin) 
Hbin = 5;
maxz = floor(max(depth(:)/Hbin))*Hbin;
z0 = (Hbin:Hbin:maxz)';
nz_fine = length(z0);
[nj, ni] = size(depth);
nk = length(kk);

%  save
save_dir = [homedir '/work_SL/data/lateral_massflx_geo_bot/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end
confg_fnm = [save_dir 'confg.mat'];
save(confg_fnm,'jj','ii','kk','*_dir','yr_s','t_al','Hbin','maxz','z0',...
    'nz_fine','thin','svref');

%%
tic
for it = 1:nt
    
    %------ filename
    dtime = dtime_al(it);

    %----- file name for saving
    savename = [save_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    if exist(savename,'file')
        fprintf(1,'\nFile already exists, SKIP: %s\n\n',savename);
        continue
    end

    %------ read 
    fnm = replace(fnm_template,{'yyyy','ddd'},...
        {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
    folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
        char('a'+month(dtime)-1), '/');
    fnm_ful = [data_dir folder_yrmon fnm];
    fprintf('Reading data from %s...\n',fnm_ful);
    %
    ssh = sub_var2(fnm_ful,[jdm idm],n2d,varid_ssh,jj,ii)/g; % m
    u3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_u,jj,ii,kk);
    v3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_v,jj,ii,kk);
    h3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_thck,jj,ii,kk) / (1000*g);
    dd = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_rho,jj,ii,kk); % kg/m^3
    rho3d = dd + 1000; 

    %------ 
    % 1. interfaces of model h
    zl = cumsum(h3d,3); % lower 
    zc = zl-h3d/2; % center
    zu = zl-h3d; % upper

    % 2. interp density on fine vertical layers
    rho1 = 1./(svref-dd*svref*svref); %[kg/m3]
    rhof = nan(nj,ni,nz_fine);
    for j = 1:nj 
        for i = 1:ni
            h1d = squeeze(h3d(j,i,:));
            kl = find(h1d>thin, 1, 'last'); 
            if isempty(kl); continue; end
            if kl == nk
                kk_temp = 1:kl;
            else
                kk_temp = 1:kl+1;
            end
            zc_1d = squeeze(zc(j,i,kk_temp));
            d1d = squeeze(rho1(j,i,kk_temp));
            rhof(j,i,:) = interp1(zc_1d,d1d,z0);
        end
    end

    %------- calc geostrophic
    f = coriolisf(plat);
    [fu, fv] = deal(coriolisf(ulat), coriolisf(vlat));
    % u comp (on v grid)
    j = 1:nj-1;
    du = nan(nj, ni, nz_fine); 
    du(j+1,:,:) = (rhof(j+1,:,:)-rhof(j,:,:))./repmat(vscy(j+1,:),[1 1 nz_fine])...
        ./repmat(fv(j+1,:),[1 1 nz_fine])*Hbin*g*svref; % [m/s]
    %bottom-up (assume bottom geostrophic velocity=0);
    du0 = du; du0(isnan(du)) = 0;
    dum = cumsum(du0(:,:,end:-1:1),3);
    ug = dum(:,:,end:-1:1); 
    ug(isnan(du)) = nan; clear dum du0

    % v
    i = 1:ni-1;
    %
    dv = nan(nj, ni, nz_fine); 
    dv(:,i+1,:) = -(rhof(:,i+1,:)-rhof(:,i,:))./repmat(uscx(:,i+1),[1 1 nz_fine])...
        ./repmat(f(:,i+1),[1 1 nz_fine])*Hbin*g*svref;
    dv0 = dv; dv0(isnan(dv)) = 0;
    dvm = cumsum(dv0(:,:,end:-1:1),3); 
    vg = dvm(:,:,end:-1:1); 
    vg(isnan(dv)) = nan; clear dvm dv0

    % averaged onto u- v- grids
    [ugeo, vgeo] = deal(nan(size(ug)));
    ugeo(1:end-1,2:end,:) = ( ug(1:end-1,1:end-1,:) + ug(2:end,1:end-1,:) ...
        + ug(2:end,2:end,:) + ug(2:end,1:end-1,:) ) / 4;
    vgeo(2:end,1:end-1,:) = ( vg(1:end-1,1:end-1,:) + vg(2:end,1:end-1,:)...
        + vg(2:end,2:end,:) + vg(2:end,1:end-1,:) ) / 4;
    
    %------ calc vertical-int mass flux, uh*rho [kg/m/s]
    % vol flx uh [m2/s]
    [uh,vh] = cal_quv(Hbin*ones(size(ugeo)),ugeo,vgeo,depth); 
    % uh*rho [kg/m/s]
    [rho_u, rho_v] = p2uv_hycom(rhof);
    [uhrho, vhrho] = deal(uh.*rho_u, vh.*rho_v); 
    % vertical int: int{uh*rho} [kg/m/s]
    [uhrho_zsum, vhrho_zsum] = deal(sum(uhrho,3,'omitnan'), sum(vhrho,3,'omitnan'));
    % lateral mass flx div [uh*rho*L / L2] = [kg/m2/s]
    div_ugeo = calc_div_hycom(uhrho_zsum,vhrho_zsum,vscx,uscy,scp2,1);
    
    %----------- save
    fprintf('Saving terms to %s...\n',savename);
    save(savename,'div_ugeo','*_zsum');
end
toc %~90s for one snap

%%
% figure
% plot_field_model2(div_ugeo,plon,plat,'lambert','balance')
% colorbar
% clim([-1 1]*5e-2)
