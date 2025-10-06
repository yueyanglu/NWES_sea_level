% 
% Calculate terms in the SSH budget (mass-conserv-based)  at EACH POINT 
% and save them at EACH time step. This is done in a large sub-region.
% The budget is for d{ssh}/dt, so no time integral is performed.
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

% times
yr_s = 2020;
[day_s, day_e, dt] = deal(1, 365*1+1, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]

% data dir and var name
data_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/expt_13.1/data/';
fnm_template = '131_archm.yyyy_ddd_12.a';
n3d = 7;

%  save
save_dir = [homedir '/work_SL/data/ssh_budgetterms_mass_new/'];
if ~exist(save_dir,'dir')
    mkdir(save_dir);
end
confg_fnm = [save_dir 'confg.mat'];
save(confg_fnm,'jj','ii','kk','data_dir','yr_s','t_al');

%% read vel, rho, and thck, calc vol transport across bndries
% [rho_zmean_t,D_rec_t] = deal(zeros(length(jj),length(ii),nt)); % for steric term, save all times since it reqires time changes

[varid_ssh, ~] = varnm2num_2d('srfhgt');
[varid_surflx, ~] = varnm2num_2d('surflx');
[varid_salflx, ~] = varnm2num_2d('salflx');
[varid_u, ~] = varnm2num_3d('u-vel');
[varid_v, ~] = varnm2num_3d('v-vel');
[varid_thck, ~] = varnm2num_3d('thknss');
[varid_rho, ~] = varnm2num_3d('density');
[varid_temp, ~] = varnm2num_3d('temp');
[varid_sal, ~] = varnm2num_3d('salin');

for it = 1:nt
    
    %------ filename
    dtime = dtime_al(it);
    fnm = replace(fnm_template,{'yyyy','ddd'},...
        {num2str(year(dtime),'%04d'),num2str(day(dtime,'dayofyear'),'%03d')});
    folder_yrmon = strcat('tarm_', num2str(year(dtime)-1900), ...
        char('a'+month(dtime)-1), '/');
    fnm_ful = [data_dir folder_yrmon fnm];
    fprintf('Reading uv from %s...\n',fnm_ful);
    if year(dtime) >= 2020 && month(dtime) >= 5
        [varid_ssh, n2d] = varnm2num_2d_new('srfhgt');
        [varid_surflx, ~] = varnm2num_2d_new('surflx');
        [varid_salflx, ~] = varnm2num_2d_new('salflx');
    else
        n2d = 18;
    end

    %----- file name for saving
    savename = [save_dir 'terms_' num2str(year(dtime),'%04d') ...
        '_',num2str(day(dtime,'dayofyear'),'%03d'),'.mat'];
    % if already exist, skip the iteration
    if exist(savename,'file')
        fprintf(1,'\nFile already exists, SKIP: %s\n\n',savename);
        continue
    end

    %------ read 
    ssh = sub_var2(fnm_ful,[jdm idm],n2d,varid_ssh,jj,ii)/g; % m
    surflx = sub_var2(fnm_ful,[jdm idm],n2d,varid_surflx,jj,ii); % heat flx [W/m^2]
    salflx = sub_var2(fnm_ful,[jdm idm],n2d,varid_salflx,jj,ii); % salt flx [g/m^2/s]
    u3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_u,jj,ii,kk);
    v3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_v,jj,ii,kk);
    h3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_thck,jj,ii,kk) / (1000*g);
    rho3d = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_rho,jj,ii,kk) + 1000; % kg/m^3
    tempsurf = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_temp,jj,ii,1); % [degC]
    salsurf = sub_var3(fnm_ful,[jdm idm kdm],n2d,n3d,varid_sal,jj,ii,1); %psu (g/kg)

    [qu,qv] = cal_quv(h3d,u3d,v3d,depth,vscx,uscy); % [u*h*L] 10^6 m^3/s

    %---- vertically averaged density, \overline{\rho}^z
    rhosurf = rho3d(:,:,1);
    D = sum(h3d,3) + ssh;
%     rho_zmean = (sum(h3d.*rho3d,3) + ssh.*rhosurf) ./ D;
    rho_zmean = (sum(h3d.*rho3d,3)) ./ D; 

    %---- mass transport accross each cell surface [kg/s]
    % first calc mass flux accross ocean surface
    % see Han et al. 2013 (JC): https://doi.org/10.1175/JCLI-D-11-00682.1
    alpha1 = gsw_alpha(salsurf,tempsurf,0); % thermal expansion [1/K]
    beta1  = gsw_beta(salsurf,tempsurf,0); % salinity contraction [1/PSU]
%     cp_t_exact = gsw_cp_t_exact(salsurf,tempsurf,0); % specific heat capacity of seawater [J/(kg*K)], or use 3996 
    % mass flux [kg/m^2/s]; 
    massflx_H = -alpha1.*surflx./3996; 
    massflx_S = beta1.*salflx;
    
    %---- vertically integrated mass transport [10^6 kg/s]
    %  mass transp across a cell face [u*rho*h*L] [10^6 kg/s]
    [rho_u, rho_v] = p2uv_hycom(rho3d);
    [urho, vrho] = deal(qu.*rho_u, qv.*rho_v);
    % vertical int mass transp: int{dz*u*rho} [kg/s]
    urho_zsum = sum(urho,3) * 1e6;
    vrho_zsum = sum(vrho,3) * 1e6;

    %---- convergence [kg/m2/s]:  
    % (delta{Fu}+delta{Fv})/ A 
    conv_Urho = -calc_div_hycom(urho_zsum,vrho_zsum,...
        onesarry,onesarry,onesarry,1) ./ scp2;

    %------- save snapshot ------
    save(savename,'rho_zmean','rhosurf','massflx_H','massflx_S','conv_Urho',...
        'D','*rho_zsum');
    fprintf('Saving terms to %s...\n',savename);

    %----------  for calc the tendency terms ------------
    % calc d/dt at current step (it), using snapshots at (it-1) and (it+1)
    % record at t-1
    % 
    [dssh_dt_now,drho_zmean_dt_now] = deal(zeros(size(plon)));
    drho3d_dt_now = zeros([size(plon) length(kk)]);

    if it >= 2
        % average the (t-1)->t and t->(t+1) forward diff, to get central diff
        dssh_dt_now = (ssh - ssh_prev) ./ (dt*86400);
        drho_zmean_dt_now = (rho_zmean - rho_zmean_prev) ./ (dt*86400);
        drho3d_dt_now = (rho3d - rho3d_prev) ./ (dt*86400);
    end
    if it >= 3
        % at t
        dssh_dt_central_prev = (dssh_dt_prev + dssh_dt_now) / 2;
        drho_zmean_dt_central_prev = (drho_zmean_dt_prev + drho_zmean_dt_now) / 2;
        drho3d_dt_central_prev = (drho3d_dt_prev + drho3d_dt_now) / 2;
    end

    %-----  save to mat file
    if it == 2 % for the first step, use forward diff
        dssh_dt = dssh_dt_now;
        drho_zmean_dt = drho_zmean_dt_now;
        drho3d_dt = drho3d_dt_now;
        drho3d_dt_zsum = sum(h3d_prev.*drho3d_dt,3) + ssh_prev.*drho3d_dt(:,:,1);
        %
        savename_last = [save_dir 'terms_' num2str(year(dtime-1),'%04d') ...
            '_',num2str(day(dtime-1,'dayofyear'),'%03d'),'.mat'];
        save(savename_last,'dssh_dt','drho_zmean_dt','drho3d_dt',...
            'drho3d_dt_zsum','-append');
    elseif it >= 3
        dssh_dt = dssh_dt_central_prev;
        drho_zmean_dt = drho_zmean_dt_central_prev;
        drho3d_dt = drho3d_dt_central_prev;
        drho3d_dt_zsum = sum(h3d_prev.*drho3d_dt,3) + ssh_prev.*drho3d_dt(:,:,1);
        %
        savename_last = [save_dir 'terms_' num2str(year(dtime-1),'%04d') ...
            '_',num2str(day(dtime-1,'dayofyear'),'%03d'),'.mat'];
        save(savename_last,'dssh_dt','drho_zmean_dt','drho3d_dt',...
            'drho3d_dt_zsum','-append');
    end
    if it == nt % for the last step, save into two files
        dssh_dt = dssh_dt_now;
        drho_zmean_dt = drho_zmean_dt_now;
        drho3d_dt = drho3d_dt_now;
        drho3d_dt_zsum = sum(h3d.*drho3d_dt,3) + ssh.*drho3d_dt(:,:,1);
        %
        save(savename,'dssh_dt','drho_zmean_dt','drho3d_dt',...
            'drho3d_dt_zsum','-append');
    end

    % save last
    ssh_prev = ssh; dssh_dt_prev = dssh_dt_now;
    rho_zmean_prev = rho_zmean; drho_zmean_dt_prev = drho_zmean_dt_now;
    %
    h3d_prev = h3d; rho3d_prev = rho3d; drho3d_dt_prev = drho3d_dt_now; 

end

%%
%{
ds1 = load('data/ssh_budgetterms_mass_new/terms_2013_001.mat');
ds2 = load('data/ssh_budgetterms_mass_new/terms_2013_002.mat');
ds3 = load('data/ssh_budgetterms_mass_new/terms_2013_003.mat');

drho_zmean_dt_re = (ds3.rho_zmean - ds1.rho_zmean) / (2*dt*86400);
err = drho_zmean_dt_re - ds2.drho_zmean_dt;
rms(err(:),'omitnan')
%}
