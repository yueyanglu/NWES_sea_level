% 
% Calculate terms in the temperature budget (dTh/dt) at EACH POINT 
% and save them at EACH time step. This is done in a large sub-region.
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
onesarry = ones(size(pscx));
flg = 1; % 1: T_x = d(Th)/dx* L [T*m]; 0: T_x = d(Th)/dx [T]
kappa = 20; % m^2/s

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*8+2, 1); % [d]
% yr_s = 2020;
% [day_s, day_e, dt] = deal(1, 366, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% data dir and var name
data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
n3d = 7;

%  save
save_dir = [homedir '/work_SL/data/Th_budgetterms_wD/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end
confg_fnm = [save_dir 'confg.mat'];
save(confg_fnm,'jj','ii','kk','data_dir','yr_s','t_al');

method = '4th_order';

%% read data
[rho_zmean_t,D_rec_t] = deal(zeros(length(jj),length(ii),nt)); % for steric term, save all times since it reqires time changes

[varid_ssh, ~] = varnm2num_2d('srfhgt');
[varid_surflx, ~] = varnm2num_2d('surflx');
[varid_u, ~] = varnm2num_3d('u-vel');
[varid_v, ~] = varnm2num_3d('v-vel');
[varid_thck, ~] = varnm2num_3d('thknss');
[varid_rho, ~] = varnm2num_3d('density');
[varid_temp, ~] = varnm2num_3d('temp');
[varid_saln, ~] = varnm2num_3d('salin');

for it = 1:nt
    
    %------ filename
    dtime = dtime_al(it);
    fnm = replace(fnm_template,{'yyyy','ddd'},...
        {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
    folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
        char('a'+month(dtime)-1), '/');
    fnm_ful = [data_dir folder_yrmon fnm];
    fprintf('Reading data from %s...\n',fnm_ful);

    %----- file name for saving
    savename = [save_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    % if already exist, skip the iteration
    if exist(savename,'file')
        fprintf(1,'\nFile already exists, SKIP: %s\n\n',savename);
        continue
    end

    %------ read 
    if year(dtime) >= 2020 && month(dtime) >= 5
        [varid_ssh, n2d] = varnm2num_2d_new('srfhgt');
        [varid_surflx, ~] = varnm2num_2d_new('surflx');
    else
        n2d = 18;
    end
    ssh = sub_var2(fnm_ful,[jdm idm],n2d,varid_ssh,jj,ii)/g; % m
    surflx = sub_var2(fnm_ful,[jdm idm],n2d,varid_surflx,jj,ii); % heat flx [W/m^2]
    u3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_u,jj,ii,kk);
    v3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_v,jj,ii,kk);
    h3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_thck,jj,ii,kk) / (1000*g);
    rho3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_rho,jj,ii,kk) + 1000; % kg/m^3
    temp3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_temp,jj,ii,kk); % [degC]

    [qu,qv] = cal_quv(h3d,u3d,v3d,depth,vscx,uscy); % [u*h*L] 10^6 m^3/s
    [qu,qv] = deal(qu*1e6,qv*1e6); % m^3/s

    %---- vertically averaged density, \overline{\rho}^z
    rhosurf = rho3d(:,:,1);
%     D = sum(h3d,3) + ssh;
%     T_zmean = (sum(h3d.*temp3d,3) + ssh.*temp3d(:,:,1)) ./ D;

    %---- surface heat transport 
    % [K m/s]
    surfflx_H = surflx./rhosurf./3996; % 3996 is heat capacity [J/(kg*K)]
    
    %---- lateral flux [uhLT] & [uT]
    [uhT,vhT] = deal(zeros(size(u3d)));
    div_uhT = zeros(size(h3d));
    [fuD,fvD, divD] = deal(zeros(size(h3d)));
    
    for ik = 1:length(kk)
        [uhT(:,:,ik),vhT(:,:,ik)] = calc_TFluxes_hycom(qu(:,:,ik),qv(:,:,ik),temp3d(:,:,ik),method);
%         [uT(:,:,ik),vT(:,:,ik)] = calc_TFluxes_hycom(u3d(:,:,ik),v3d(:,:,ik),temp3d(:,:,ik),method);

        % grad: d(T*h)/dx*L [T*m]
        [dtdx,dtdy] = calc_GxGy_HYCOM(temp3d(:,:,ik),h3d(:,:,ik),...
            depth,uscx,uscy,vscx,vscy,flg);
        % diffusive flx = ka*grad [m3/s T]
        fuD(:,:,ik) = kappa * dtdx;
        fvD(:,:,ik) = kappa * dtdy;

        % div [m/s T]
        div_uhT(:,:,ik) = calc_div_hycom(uhT(:,:,ik),vhT(:,:,ik),...
            onesarry,onesarry,scp2,1);
        divD(:,:,ik) = calc_div_hycom(fuD(:,:,ik),fvD(:,:,ik),...
            onesarry,onesarry,scp2,1);
    end
    % vertical sum
    uhT_zsum = sum(uhT,3, 'omitnan');
    vhT_zsum = sum(vhT,3, 'omitnan');
%     uT_zsum = sum(uT,3, 'omitnan');
%     vT_zsum = sum(vT,3, 'omitnan');
    % div{uT}/h *dz = [m/s T]
    div_zsum = sum(div_uhT, 3, 'omitnan');
%     div_zsum2 = calc_div_hycom(uhT_zsum,vhT_zsum,...
%             onesarry,onesarry,scp2,1);
    %
    fuD_zsum = sum(fuD,3, 'omitnan');
    fvD_zsum = sum(fvD,3, 'omitnan');
    divD_zsum = sum(divD, 3, 'omitnan');
    
    %------- save snapshot ------
    save(savename,'*_zsum','surfflx_H','T_zmean'); % 'D',
    fprintf('Saving terms to %s...\n',savename);

    %----------------- calc tend
    [dTdt_now, dhdt_now, dThdt_now] = deal(zeros([size(plon) length(kk)])); % kg/m^3/s

    if it >= 2
        % average the (t-1)->t and t->(t+1) forward diff, to get central diff
        dTdt_now = (temp3d - temp3d_prev) ./ (dt*86400);
        dhdt_now = (h3d - h3d_prev) ./ (dt*86400);
        dThdt_now = (temp3d.*h3d - temp3d_prev.*h3d_prev) ./ (dt*86400);
    end
    if it >= 3
        % at t
        dTdt_central_prev = (dTdt_prev + dTdt_now) / 2;
        dhdt_central_prev = (dhdt_prev + dhdt_now) / 2;
        dThdt_central_prev = (dThdt_prev + dThdt_now) / 2;
    end

    %------- save snapshot ------
    if it == 2 % for the first step, use forward diff
        dTdt = dTdt_now;
        dhdt = dhdt_now;
        dThdt = dThdt_now;
        dTdt_zsum = sum(h3d_prev.*dTdt,3) + ssh_prev.*dTdt(:,:,1);
        dTdt_zsum_nossh = sum(h3d_prev.*dTdt,3);
        Tdhdt_zsum = sum(temp3d_prev.*dhdt,3);
        dThdt_zsum = sum(dThdt,3);
        %
        savename_last = [save_dir 'terms_' num2str(year(dtime-1),'%04d') ...
            '_',num2str(day(dtime-1,'dayofyear'),'%03d'),'.mat'];
        save(savename_last,'dTdt_zsum','Tdhdt_zsum','dTdt_zsum_nossh',...
            'dThdt_zsum','-append');
    elseif it >= 3
        dTdt = dTdt_central_prev;
        dhdt = dhdt_central_prev;
        dThdt = dThdt_central_prev;
        dTdt_zsum = sum(h3d_prev.*dTdt,3) + ssh_prev.*dTdt(:,:,1);
        dTdt_zsum_nossh = sum(h3d_prev.*dTdt,3);
        Tdhdt_zsum = sum(temp3d_prev.*dhdt,3);
        dThdt_zsum = sum(dThdt,3);
        %
        savename_last = [save_dir 'terms_' num2str(year(dtime-1),'%04d') ...
            '_',num2str(day(dtime-1,'dayofyear'),'%03d'),'.mat'];
        save(savename_last,'dTdt_zsum','Tdhdt_zsum','dTdt_zsum_nossh',...
            'dThdt_zsum','-append');
    end
    if it == nt % for the last step, save into two files
        dTdt = dTdt_now;
        dhdt = dhdt_now;
        dThdt = dThdt_now;
        dTdt_zsum = sum(h3d.*dTdt,3) + ssh.*dTdt(:,:,1);
        dTdt_zsum_nossh = sum(h3d.*dTdt,3);
        Tdhdt_zsum = sum(temp3d.*dhdt,3);
        dThdt_zsum = sum(dThdt,3);
        %
        save(savename,'dTdt_zsum','Tdhdt_zsum','dTdt_zsum_nossh',...
            'dThdt_zsum','-append');
    end

    % save last
    temp3d_prev = temp3d; 
    dTdt_prev = dTdt_now; dhdt_prev = dhdt_now; dThdt_prev = dThdt_now;
    h3d_prev = h3d; ssh_prev = ssh;
end

%% plot
%{
figure
plot_field_model(div_zsum,plon,plat,'balance');
m_gshhs_l('patch',[.8 .8 .8]);
colorbar
clim([-1 1]*1e-3)

figure
plot_field_model(dTdt_zsum,plon,plat,'balance');
m_gshhs_l('patch',[.8 .8 .8]);
colorbar
clim([-1 1]*1e-3)

figure
plot_field_model(surfflx_H,plon,plat,'balance');
m_gshhs_l('patch',[.8 .8 .8]);
colorbar
clim([-1 1]*1e-3)
%}