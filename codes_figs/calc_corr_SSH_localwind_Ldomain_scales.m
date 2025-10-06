% 
% Calc the point-wise correlation btw area-mean ssh and local wind stress
% 
clear
homedir = getenv('HOME');
addpath(genpath([homedir '/funcs']));
addpath(genpath([homedir '/mytoolbox']));
addpath(genpath([homedir '/work_SL']));

%% read grid and depth
grid_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/topo/';
jj = 751:1600;
ii = 501:1400;
read_HYCOM_griddep;
kk = 1:kdm;
g = 9.806;
scp2 = pscx.*pscy;

% times
yr_s = 2013;
[day_s, day_e, dt] = deal(1, 365*8+2, 1); % [d]
tunit = ['days since ' num2str(yr_s) '-01-01 12:00:00'];
t_al = day_s:dt:day_e;
nt = length(t_al);
dtime_al = cftime(t_al'-1, tunit); %[nt-1]
% 
island = isnan(depth);
ds_mask = load('data/ATLg0.08_landmask_uv.mat');
islandu = ds_mask.islandu(jj,ii);
islandv = ds_mask.islandv(jj,ii);

% -------- for wind
wind_dir = '/nexsan/people/xbxu/hycom/ATLg0.08/wind_daymn/';
fnmE_template = 'tauewd_YYYM_daymn.a'; % zonal comp, data is saved in monthly file
fnmN_template = 'taunwd_YYYM_daymn.a'; % merid comp

%% subsample the grid to save time

jj_do = 1:2:length(jj);
ii_do = 1:2:length(ii);
f2d = NaN*depth;
f2d(jj_do,ii_do) = depth(jj_do,ii_do);

% 
X = plon;
Y = plat;
f2d_nonan = f2d;
X(isnan(f2d_nonan)) = [];
Y(isnan(f2d_nonan)) = [];
f2d_nonan(isnan(f2d_nonan)) = [];

F = scatteredInterpolant(X',Y',f2d_nonan');
fq = F(plon(:),plat(:));
fq_2d = reshape(fq,size(plon));
fq_2d(isnan(depth)) = NaN;

%% 
[taux_p_t, tauy_p_t, curl_p_t] = deal(zeros(length(jj),length(ii),nt));

for it = 1:nt
    
    %------ filename
    dtime = dtime_al(it);
    fnmE = replace(fnmE_template,{'YYY','M'},...
        {num2str(year(dtime)-1900),char('a'+month(dtime)-1)});
    fnmE_ful = [wind_dir fnmE];
    fnmN = replace(fnmN_template,{'YYY','M'},...
        {num2str(year(dtime)-1900),char('a'+month(dtime)-1)});
    fnmN_ful = [wind_dir fnmN];
    fprintf('Reading wind from: %s...\n',fnmN_ful);
    %
    n2d = eomday(year(dtime),month(dtime)); % numer of days in current mon/year
    varid = day(dtime,'dayofmon'); % day of month
    taux = sub_var2(fnmE_ful,[jdm idm],n2d,varid,jj,ii); %N/m2 = kg/m/s^2
    tauy = sub_var2(fnmN_ful,[jdm idm],n2d,varid,jj,ii); 
    %
    curl = calc_curl_hycom(taux,tauy,qscx,qscy); % q-point

    % --- process tau
    [taux_p,tauy_p] = uv2p_hycom(taux,tauy);
%     curl_p = NaN*taux_p;
%     curl_p(1:end-1,1:end-1) = ( curl(1:end-1,1:end-1) + curl(2:end,1:end-1) ...
%     + curl(2:end,2:end) + curl(2:end,1:end-1) ) / 4;
    % remove land
%     taux_p(island) = NaN;
%     tauy_p(island) = NaN;
%     curl_p(island) = NaN;

    %
    taux_p_t(:,:,it) = taux_p;  
    tauy_p_t(:,:,it) = tauy_p; 
%     curl_p_t(:,:,it) = curl_p;
end
% tau_norm_t = sqrt(taux_p_t.^2 + tauy_p_t.^2);

%% calc corr (and decompose)

% --- load ssh budget terms
fnm_ssh = [homedir '/work_SL/data/isobath200m/sshbudget_mass_iso200m_8yrs.mat'];
ds = load(fnm_ssh);

% [conv_ss,~] = season(conv_fil, dtime_al,'full');

% ---- reference 1d time series and its compositions
f1dref = detrend(ds.lateral);
% 1yr
f1dref_1yr = movmean(f1dref,[182 183]);
% ss
[f1dref_ss,~] = season(f1dref,dtime_al,'full');
f1dref_season = movmean(f1dref_ss,[44 45]);
% intra
f1dref_10d = movmean(f1dref,[4 5]);
f1dref_90d = movmean(f1dref,[44 45]);
f1dref_intra = f1dref_10d - f1dref_90d;
% high freq
f1dref_hfreq = f1dref - f1dref_10d;

% 
[corr2taux_1yr, corr2taux_ss, corr2taux_intra, corr2taux_hfreq,...
    corr2tauy_1yr, corr2tauy_ss, corr2tauy_intra, corr2tauy_hfreq] = ...
    deal( zeros(length(jj),length(ii)) );

jj_do = 1:1:length(jj);
ii_do = 1:1:length(ii);

tic 
for j = jj_do
    display(['Doing j=',num2str(j)]);
    for i = ii_do
        
        % ----- ----- local time series, e.g., taux, curl
        taux1d = detrend(squeeze(taux_p_t(j,i,:)));
        tauy1d = detrend(squeeze(tauy_p_t(j,i,:)));

        %----- decompose each local time series
        % 1 yr
        taux1d_1yr = movmean(taux1d,[182 183]);
        tauy1d_1yr = movmean(tauy1d,[182 183]);

        % 2. seasonal cycle: climatological + 90d sliding average
        [taux1d_ss,~] = season(taux1d,dtime_al,'full');
        [tauy1d_ss,~] = season(tauy1d,dtime_al,'full');
        taux1d_season = movmean(taux1d_ss,[44 45]);
        tauy1d_season = movmean(tauy1d_ss,[44 45]);

        % 3. intra-seasonal (10-90d): 10d sliding aver - 90d sliding aver 
        taux1d_10d = movmean(taux1d,[4 5]);
        tauy1d_10d = movmean(tauy1d,[4 5]);
        taux1d_90d = movmean(taux1d,[44 45]);
        tauy1d_90d = movmean(tauy1d,[44 45]);
        taux1d_intra = taux1d_10d - taux1d_90d;
        tauy1d_intra = tauy1d_10d - tauy1d_90d;

        % 4. high-freq: below 10d
        taux1d_hfreq = taux1d - taux1d_10d;
        tauy1d_hfreq = tauy1d - tauy1d_10d;

        %------- calc corr
        % 1yr
        temp = corrcoef(taux1d_1yr, f1dref_1yr); 
        corr2taux_1yr(j,i) = temp(2);   
        temp = corrcoef(tauy1d_1yr, f1dref_1yr); 
        corr2tauy_1yr(j,i) = temp(2);  
        % ss
        temp = corrcoef(taux1d_season, f1dref_season); 
        corr2taux_ss(j,i) = temp(2);  
        temp = corrcoef(tauy1d_season, f1dref_season); 
        corr2tauy_ss(j,i) = temp(2);  
        % intra
        temp = corrcoef(taux1d_intra, f1dref_intra); 
        corr2taux_intra(j,i) = temp(2);  
        temp = corrcoef(tauy1d_intra, f1dref_intra); 
        corr2tauy_intra(j,i) = temp(2);  
        % high freq
        temp = corrcoef(taux1d_hfreq, f1dref_hfreq); 
        corr2taux_hfreq(j,i) = temp(2);  
        temp = corrcoef(tauy1d_hfreq, f1dref_hfreq); 
        corr2tauy_hfreq(j,i) = temp(2);  

    end
end
toc % 10840s

savefnm = [homedir '/work_SL/data/isobath200m/corr_localwind_sshbudget_Ldomain_scales_new.mat'];
save(savefnm,'corr2*','f1dref*','jj','ii')


