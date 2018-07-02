
clear; close all ;

%DBfolder = [pwd,'/nifeadb'];
addpath ([pwd,'/peak-detector-master'])
addpath([pwd,'/peak-detector-master/sources'])
addpath ([pwd,'/mcode'])
addpath ([pwd,'/decomposition code'])
%addpath([pwd,'/fecgsyn/fecgsyn/fecgsyn-master/subfunctions/extraction-methods'])
%addpath([pwd,'/fecgsyn/fecgsyn/fecgsyn-master/subfunctions/extraction-methods/libs'])
%addpath([pwd,'/fecgsyn/fecgsyn/fecgsyn-master/subfunctions/extraction-methods/libs/FastICA_25'])
addpath([pwd,'D:/duke box/Box Sync/fECG_project/Code Archive3/Code Archive3/fecgsyn']);

%==================== SQI paremeters set up==========================%
opt = struct(...
    'SIZE_WIND',4,... % define the window for the bSQI check on the ECG
    'LG_MED',0,... % take the median SQI using X nearby values,  so if LG_MED = 3, we take the median of the 3 prior and 3 posterior windows
    'REG_WIN',1,... % how frequently to check the SQI for switching - i.e., if REG_WIN = 1, then we check the signals every second to switch
    'THR',0.150,... % the width, in seconds, used when comparing peaks in the F1 based ECG SQI
    'SQI_THR',0.8,... % the SQI threshold - we switch signals if SQI < this value
    'USE_PACING',1,... % flag turning on/off the pacing detection/correction
    'ABPMethod','wabp',... % ABP peak detection method (wabp, delineator)
    'SIMPLEMODE',0,... % simple mode only uses the first ABP and ECG signal, and ignores all others
    'DELAYALG', 'map',... % algorithm used to determine the delay between the ABP and the ECG signal
    ... % jqrs parameters - the custom peak detector implemented herein
    'JQRS_THRESH', 0.3,... % energy threshold for defining peaks
    'JQRS_REFRAC', 0.25,... % refractory period in seconds
    'JQRS_INTWIN_SZ', 7,...
    'JQRS_WINDOW', 15);

%============================== parameters setup ===================

basicTF.win = 500;
basicTF.hop = 20;
basicTF.fs = 100;
basicTF.fr = 0.02;
basicTF.feat = 'SST11';
advTF.num_tap = 1;%num_tap(cc);
advTF.win_type = 'Flattop'; %{'Gaussian','Thomson','multipeak','SWCE'}; %}
%advTF.win_type = 'Hamming'; %{'Gaussian','Thomson','multipeak','SWCE'}; %}
advTF.Smo = 1;
advTF.Rej = 0;
advTF.ths = 1E-6;
advTF.HighFreq = 10/100;
advTF.LowFreq = 0.5/100;
advTF.lpc = 0;
cepR.g = 0.3; % g(cc);%0.06;
cepR.Tc=0;
P.num_s = 1;
P.num_c = 1;


num_med = 101;% length of median filter (suggest: 101)
num_med_l = 601;% length of long window median filter for morphology preservation (suggest: 601)
num_med_s = 201;% length of short window median filter for morphology preservation (suggest: 601)
num_nonlocal = 20;% number of waveform for nonlocal median
lam_curve = 10 ;% lambda for curve extraction (suggest: 10)
lam_beat = 50 ;% lambda for beat tracking (suggest: 20)
win = 500 ;% lambda for beat tracking (suggest: 20)
num_tap = 1 ;


disp([num_med num_nonlocal lam_curve lam_beat]) ;


alphaN = 7; % # direction of linear combinations = 2*alphaN+1
OptimalShrinkageOpt = 'op'; % Optimal shrinkage norm options: 'fro', 'nuc', 'op'


final_mbeats = {};
final_fbeats = {};
final_aECG = {};
final_Om = {};
final_I2_orig = {};
final_Of = {};
TTT  = tic ;
sig_c = {};
ARR = ["01","02","03","04","05","06","07","08","09","10","11","12"];
NR =["01","02","03","04","05","06","07","08","09","10","11","12","13","14"];
%load siganls from cinc2013
HF_CUT = 100;% high cut frequency
[b_lp,a_lp] = butter(5,HF_CUT/(1000/2),'low');
wo = 50/(1000/2);  bw = wo/35;
[b_notch,a_notch] = iirnotch(wo,bw); %notch filter
wo2 = 60/(1000/2);  bw2 = wo2/35;
[b_notch2,a_notch2] = iirnotch(wo2,bw2); %notch filter
%{
for sub_i = 1:length(ARR)
    dname = char(strcat("nifeadb/ARR_",ARR(sub_i)));
    [aOm_info,Fs]=wfdbdesc(dname);
    fs = Fs(1); %#sampling rate
    recorddata = rdsamp(dname);
    recorddata = recorddata(:,2:end);
    
    
    if fs~= 1000
        recorddata = resample(recorddata,1000,fs);
    end
    [nsamples,~] = size(recorddata);
    recorddata = recorddata(1:(floor(nsamples/1000)*1000),:);
    sig_c{sub_i} = recorddata;
    
    
end

%}
% Filter signals
load('nifeadb_shrinkage_setup')


%%detrend 2





% Start of decomposition
cc = 0;
fs=1000;%all data were resampled to fs = 1000;
alpha_c = {};

for sub_i = 4%:length(ARR)
    
    PAIRidx = 0 ;
    FILENAME = ['/a' sprintf('%02d',sub_i)] ;
    %[ann0] = load([DBfolder '/' FILENAME '.fqrs.txt']);
 
    recorddata0 = x_up_c{sub_i};
    recorddata_real = x_up_c_real{sub_i};
    [n_ch,~] = size(recorddata0);
    for ch_i =1:(n_ch-1)
        for ch_i2 = (ch_i+1):n_ch
            
            cc = cc+1;
            PAIRidx = PAIRidx + 1
            tic;
            
            %read data
            sig1 = recorddata0(ch_i,:);
            sig2 = recorddata0(ch_i2,:);
            sig1_real = recorddata_real(ch_i,:);
            sig2_real = recorddata_real(ch_i2,:);
            
            alpha_ind = ([1:alphaN*2]-alphaN)./alphaN;
            total_result = zeros(length(alpha_ind),7);
            
            alpha_sig_c = {}; % linear combinations used for fusion
            alpha_mbeats_c = {}; % maternal R peals for fusion
            alpha_hrv_c = []; % detected mECF hear rate variation
            
            for i = 1:length(alpha_ind)
                alpha = alpha_ind(i);
                x0 = sqrt(1-alpha^2).*sig1 + alpha .* sig2;
                x0_real = sqrt(1-alpha^2).*sig1_real + alpha .* sig2_real;
                magnitude = 10/median(abs(x0_real));
                x0 = x0*magnitude; x0_real = x0_real*magnitude;
                %% Compute mbeats
                %get maternal R peaks
                [x0, x0_real,mbeats, mbeats_q, R_amp, S_amp, tfrrM, HR_ma, tfrtic, t] = mbeats_extract_real(x0,x0_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
                alpha_sig_c{i} = x0;
                alpha_mbeats_c{i} = mbeats;
                hrv = abs(diff(diff(mbeats)));
                hrv = sqrt(sum(hrv.^2)/length(hrv));
                alpha_hrv_c = [alpha_hrv_c,hrv];
              
            end
            [~,index] = sort(alpha_hrv_c);
            index = index(1:7);
            % select combinations with the first 10 smallest hrv
            for jj = 1:length(index)
                asig_c{jj} = alpha_sig_c{index(jj)};
                ambeats_c{jj} = alpha_mbeats_c{index(jj)};
            end
            mbeats_fus = fusion_mbeats(ambeats_c,asig_c,fs); % Fusion mbeats
            
            if length(mbeats_fus)>1
                RRI = diff(mbeats_fus); RRI = [RRI(1),RRI];
                HR_ma_fus = interp1(mbeats_fus, 60*fs./RRI, 1:200:length(x0),'nearest','extrap') ;
                HR_ma_fus = round(HR_ma_fus);
                HR_ma_fus(HR_ma_fus<0) = 0;
                
            else
                disp('bad fusion result');
                [sig1, sig1_real,mbeats_p1, mbeats_q1, R_amp1, S_amp1, tfrrM, HR_ma_fus, tfrtic, t] = mbeats_extract_real(sig1,sig1_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
                %[sig2, sig2_real,mbeats_p2, mbeats_q2, R_amp2, S_amp2, tfrrM, HR_ma, tfrtic, t] = mbeats_extract_real(sig2,sig2_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
                mbeats_fus = mbeats_p1;
                
            end
            
            for i = 1:length(alpha_ind)
                % Get estimated mECG and rough fECG using fusion mbeats
                alpha = alpha_ind(i);
                x0 = sqrt(1-alpha^2).*sig1 + alpha .* sig2;
                x0_real = sqrt(1-alpha^2).*sig1_real + alpha .* sig2_real;
                magnitude = 10/median(abs(x0_real));
                x0 = x0*magnitude; x0_real = x0_real*magnitude;

                [mbeats_p_fus, mbeats_q_fus, R_amp_fus, S_amp_fus,Po_fus] = mbeats_modify(x0,mbeats_fus); % Relocate fusion mbeats at peaks
                x0_fus = x0*Po_fus; x0_real_fus = x0_real*Po_fus;
                % get estimated mECG bu optimal shrinkage with/without morphology
                %[Om_fus,Om_real_fus] =ECG_shrinkage( x0_fus,x0_real_fus, mbeats_p_fus, mbeats_q_fus, OptimalShrinkageOpt,num_nonlocal, 0);
                Om_real_fus =ECG_shrinkage_cluster( x0_real_fus, mbeats_p_fus, OptimalShrinkageOpt,"kmeans",num_nonlocal, 0);
                Om_fus = ECG_detrend(Om_real_fus,100,200,0);
                I2_orig_fus = x0_fus-Om_fus;
                I2_orig_real_fus = x0_real_fus-Om_real_fus;
                I2_orig_fus = ECG_detrend(I2_orig_fus, num_med, num_med_l, 0);
                I2_orig_real_fus = ECG_detrend(I2_orig_real_fus, num_med_s, num_med_l, 0);
                
                %find fECG peak locations with fusion mECG
                [I2_orig_fus,I2_orig_real_fus, fbeats_fus, fbeats_fus_q, fR_amp, fS_amp, tfrrF, HR_fe, tfrtic, t] = fbeats_extract_real(I2_orig_fus,I2_orig_real_fus,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 0, HR_ma_fus);
                %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
                
                % Get estimated mECG and rough fECG without fusion mbeats
                
                [x0, x0_real,mbeats, mbeats_q, R_amp, S_amp, tfrrM, HR_ma, tfrtic, t] = mbeats_extract_real(x0,x0_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
                
                %[Om,Om_real] = ECG_shrinkage( x0,x0_real, mbeats, mbeats_q, OptimalShrinkageOpt,num_nonlocal, 0);
                Om_real =ECG_shrinkage_cluster( x0_real, mbeats, OptimalShrinkageOpt,"kmeans",num_nonlocal, 0);
                Om = ECG_detrend(Om_real,100,200,0);
                
                I2_orig = x0-Om;
                I2_orig_real = x0_real-Om_real;
                I2_orig = ECG_detrend(I2_orig, num_med, num_med_l, 0);
                I2_orig_real = ECG_detrend(I2_orig_real, round(num_med_s/2),round(num_med_l/2), 1);
                %% %find fECG peak locations without fusion mECG
                [I2_orig,I2_orig_real, fbeats, fbeats_q, fR_amp, fS_amp, tfrrF, HR_fe, tfrtic, t] = fbeats_extract_real(I2_orig,I2_orig_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 0, HR_ma);
                
                if i == 1
                    
                    bsqi_index_old = -inf;
                    
                end
                %get bsqi
                [ ~, sqi_f_fus] = detect_bsqi(I2_orig_fus', {'ECG'}, fs, opt, fbeats_fus);
                [ ~, sqi_f] = detect_bsqi(I2_orig', {'ECG'}, fs, opt, fbeats);
                bsqi_index_fus = median(sqi_f_fus{1});
                bsqi_index = median(sqi_f{1});
                
                %Decide using fusion or not by bsqi
                if bsqi_index_fus>bsqi_index
                    bsqi_index = bsqi_index_fus;
                    fbeats = fbeats_fus;
                    mbeats = mbeats_p_fus;
                    I2_orig = I2_orig_fus;
                    I2_orig_real = I2_orig_real_fus;
                    Om = Om_fus;
                    Om_real = Om_real_fus;
                    x0_real = x0_real_fus;
                    x0 = x0_fus;
                    
                end
                
                
                if (bsqi_index>bsqi_index_old)
                    alpha_current = alpha ;
                    bsqi_index_old = bsqi_index;
                    mbeats_current = mbeats;
                    fbeats_current = fbeats;
                    x0_current = x0/magnitude;
                    x0_real_current = x0_real/magnitude;
                    I2_orig_current = I2_orig/magnitude;
                    I2_orig_real_current = I2_orig_real/magnitude;
                    Om_real_current = Om_real/magnitude;
                    
                end
                
                
                
            end
            
            alpha = alpha_current ;
            fbeats = fbeats_current;
            mbeats = mbeats_current;
            x0_real = x0_real_current;
            Om_real = Om_real_current;
            I2_orig_real = I2_orig_real_current;
            Of_real = compute_morph_nonlocal_median(I2_orig_real, fbeats, num_nonlocal, 1000);
            %Of_real = ECG_shrinkage_cluster( I2_orig_real, fbeats, OptimalShrinkageOpt,"kmeans",num_nonlocal, 0);
            %{
            clear Ot tempb
            %%
            gtbeats = ann0;
            
            mbeats = mbeats(mbeats>2000); mbeats = mbeats(mbeats<58000);
            fbeats = fbeats(fbeats>2000); fbeats = fbeats(fbeats<58000);
            gtbeats = gtbeats(gtbeats>2000); gtbeats = gtbeats(gtbeats<58000);
            
            [F1_m,MAE,PPV,SE,TP,FN,FP] = Bxb_compare(gtbeats, mbeats, 50);
            [F1_f,MAE,PPV,SE,TP,FN,FP] = Bxb_compare(gtbeats, fbeats, 50);
            
            if F1_m>F1_f
                [fbeats, mbeats] = deal(mbeats, fbeats);
                [Of_real, Om_real] = deal(Om_real, Of_real);
            end
            [F1,MAE,PPV,SE,TP,FN,FP] = Bxb_compare(gtbeats, fbeats, 50);
            
            
            F1
            total_F1(sub_i, PAIRidx) = F1 ;
            total_MAE(sub_i, PAIRidx) = MAE;
            total_PPV(sub_i, PAIRidx) = PPV;
            total_SE(sub_i, PAIRidx) = SE;
            total_TP(sub_i, PAIRidx) = TP;
            total_FN(sub_i, PAIRidx) = FN;
            total_FP(sub_i, PAIRidx) = FP;
            total_time(sub_i, PAIRidx) = toc;
            total_swap(sub_i, PAIRidx) = swap;
            %}
            final_mbeats{sub_i,PAIRidx} = mbeats;
            final_fbeats{sub_i,PAIRidx} = fbeats;
            final_aECG{sub_i,PAIRidx} = x0_real;
            final_Om{sub_i,PAIRidx} = Om_real;
            final_Of{sub_i,PAIRidx} = Of_real;
            final_I2_orig{sub_i,PAIRidx}  = I2_orig_real;
            alpha_c{sub_i,PAIRidx}  = alpha;
            %{
            if F1 < 0.9
                
                %disp(F1)
                if 0
                    subplot(length(alpha_ind), 1, 1) ; title(['F1 = ',num2str(F1)]) ;
                    export_fig([num2str(sub_i),'_',num2str(PAIRidx)],'-transparent','-m2') ;
                end
            end
            %}
        end
    end
end

%save('cinc_shrinkage_ch2_F10628','total_F1', 'total_MAE', 'total_PPV', 'total_SE','total_TP','total_FN','total_FP','total_time','total_swap','alpha_c');
save('nifeadb_shrinkage_ch2_signals0628','final_mbeats','final_fbeats','final_aECG','final_Om','final_Of','final_I2_orig','alpha_c');
%disp([num2str(error_count) ' errors occuredd'])

toc(TTT) ;
for sub_i = 4%1:12
[~,pair_count] = size(final_I2_orig);
data = [];
for i = [1,2,3,5,6,8]
        data = [data;final_I2_orig{sub_i,i}];
end
[outcomps,qrs_method,W] = FECGSYN_bss_extraction(data','JADEICA',1000,1,1);
end

%{

BADAndreotti2014 = [54] ;
GOODA2014 = setdiff([1:75],BADAndreotti2014) ;
BADBehar2014 = [33 38 47 52 54 71 74] ;
GOODB2014 = setdiff([1:75], BADBehar2014) ;

CH = []; for ii=1:75; [a,b]=sort(total_F1(ii,:),'descend'); CH=[CH b(1)]; end
TTP = 0 ; TFP = 0 ; TFN = 0 ;
for ii=GOODA2014; TTP=TTP+total_TP(ii,CH(ii)); TFN=TFN+total_FN(ii,CH(ii)); TFP=TFP+total_FP(ii,CH(ii)); end

QF1=[]; for ii=GOODA2014; QF1=[QF1 total_F1(ii,CH(ii))]; end
QMAE=[]; for ii=GOODA2014; QMAE=[QMAE total_MAE(ii,CH(ii))]; end
QPPV=[]; for ii=GOODA2014; QPPV=[QPPV total_PPV(ii,CH(ii))]; end
QSE=[]; for ii=GOODA2014; QSE=[QSE total_SE(ii,CH(ii))]; end

disp(['(best, No A) Total F1 all =',num2str(2*TTP./(2*TTP+TFP+TFN))]) ;
disp(['(best, No A) Mean (std) F1 all = ',num2str(mean(QF1)),' ',num2str(std(QF1))]) ;
disp(['(best, No A) Mean (std) PPV all = ',num2str(mean(QPPV)),' ',num2str(std(QPPV))]) ;
disp(['(best, No A) Mean (std) SE all = ',num2str(mean(QSE)),' ',num2str(std(QSE))]) ;
disp(['(best, No A) Mean (std) MAE all = ',num2str(mean(QMAE)),' ',num2str(std(QMAE))]) ;

disp(['(best, No A) Median (IQR) F1 all = ',num2str(median(QF1)),' ',num2str(iqr(QF1))]) ;
disp(['(best, No A) Median (IQR) PPV all = ',num2str(median(QPPV)),' ',num2str(iqr(QPPV))]) ;
disp(['(best, No A) Median (IQR) SE all = ',num2str(median(QSE)),' ',num2str(iqr(QSE))]) ;
disp(['(best, No A) Median (IQR) MAE all = ',num2str(median(QMAE)),' ',num2str(iqr(QMAE))]) ;


TTP = 0 ; TFP = 0 ; TFN = 0 ;
for ii=GOODB2014; TTP=TTP+total_TP(ii,CH(ii)); TFN=TFN+total_FN(ii,CH(ii)); TFP=TFP+total_FP(ii,CH(ii)); end

QF1=[]; for ii=GOODB2014; QF1=[QF1 total_F1(ii,CH(ii))]; end
QMAE=[]; for ii=GOODB2014; QMAE=[QMAE total_MAE(ii,CH(ii))]; end
QPPV=[]; for ii=GOODB2014; QPPV=[QPPV total_PPV(ii,CH(ii))]; end
QSE=[]; for ii=GOODB2014; QSE=[QSE total_SE(ii,CH(ii))]; end

disp(['(best, No B) Total F1 all =',num2str(2*TTP./(2*TTP+TFP+TFN))]) ;
disp(['(best, No B) Mean (std) F1 all = ',num2str(mean(QF1)),' ',num2str(std(QF1))]) ;
disp(['(best, No B) Mean (std) PPV all = ',num2str(mean(QPPV)),' ',num2str(std(QPPV))]) ;
disp(['(best, No B) Mean (std) SE all = ',num2str(mean(QSE)),' ',num2str(std(QSE))]) ;
disp(['(best, No B) Mean (std) MAE all = ',num2str(mean(QMAE)),' ',num2str(std(QMAE))]) ;

disp(['(best, No B) Median (IQR) F1 all = ',num2str(median(QF1)),' ',num2str(iqr(QF1))]) ;
disp(['(best, No B) Median (IQR) PPV all = ',num2str(median(QPPV)),' ',num2str(iqr(QPPV))]) ;
disp(['(best, No B) Median (IQR) SE all = ',num2str(median(QSE)),' ',num2str(iqr(QSE))]) ;
disp(['(best, No B) Median (IQR) MAE all = ',num2str(median(QMAE)),' ',num2str(iqr(QMAE))]) ;



%===============
fprintf('=======================\n')


fprintf(['(No A) 1+2 : median F1 = ',num2str(median(total_F1(GOODA2014,1))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,1))),')\n']) ;
fprintf(['(No A) 1+3 : median F1 = ',num2str(median(total_F1(GOODA2014,2))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,2))),')\n']) ;
fprintf(['(No A) 1+4 : median F1 = ',num2str(median(total_F1(GOODA2014,3))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,3))),')\n']) ;
fprintf(['(No A) 2+3 : median F1 = ',num2str(median(total_F1(GOODA2014,4))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,4))),')\n']) ;
fprintf(['(No A) 2+4 : median F1 = ',num2str(median(total_F1(GOODA2014,5))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,5))),')\n']) ;
fprintf(['(No A) 3+4 : median F1 = ',num2str(median(total_F1(GOODA2014,6))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,6))),')\n']) ;

fprintf(['(No A) 1+2 : mean F1 = ',num2str(mean(total_F1(GOODA2014,1))),' (std = ',num2str(std(total_F1(GOODA2014,1))),')\n']) ;
fprintf(['(No A) 1+3 : mean F1 = ',num2str(mean(total_F1(GOODA2014,2))),' (std = ',num2str(std(total_F1(GOODA2014,2))),')\n']) ;
fprintf(['(No A) 1+4 : mean F1 = ',num2str(mean(total_F1(GOODA2014,3))),' (std = ',num2str(std(total_F1(GOODA2014,3))),')\n']) ;
fprintf(['(No A) 2+3 : mean F1 = ',num2str(mean(total_F1(GOODA2014,4))),' (std = ',num2str(std(total_F1(GOODA2014,4))),')\n']) ;
fprintf(['(No A) 2+4 : mean F1 = ',num2str(mean(total_F1(GOODA2014,5))),' (std = ',num2str(std(total_F1(GOODA2014,5))),')\n']) ;
fprintf(['(No A) 3+4 : mean F1 = ',num2str(mean(total_F1(GOODA2014,6))),' (std = ',num2str(std(total_F1(GOODA2014,6))),')\n']) ;

fprintf(['(No B) 1+2 : median F1 = ',num2str(median(total_F1(GOODB2014,1))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,1))),')\n']) ;
fprintf(['(No B) 1+3 : median F1 = ',num2str(median(total_F1(GOODB2014,2))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,2))),')\n']) ;
fprintf(['(No B) 1+4 : median F1 = ',num2str(median(total_F1(GOODB2014,3))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,3))),')\n']) ;
fprintf(['(No B) 2+3 : median F1 = ',num2str(median(total_F1(GOODB2014,4))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,4))),')\n']) ;
fprintf(['(No B) 2+4 : median F1 = ',num2str(median(total_F1(GOODB2014,5))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,5))),')\n']) ;
fprintf(['(No B) 3+4 : median F1 = ',num2str(median(total_F1(GOODB2014,6))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,6))),')\n']) ;

fprintf(['(No B) 1+2 : mean F1 = ',num2str(mean(total_F1(GOODB2014,1))),' (std = ',num2str(std(total_F1(GOODB2014,1))),')\n']) ;
fprintf(['(No B) 1+3 : mean F1 = ',num2str(mean(total_F1(GOODB2014,2))),' (std = ',num2str(std(total_F1(GOODB2014,2))),')\n']) ;
fprintf(['(No B) 1+4 : mean F1 = ',num2str(mean(total_F1(GOODB2014,3))),' (std = ',num2str(std(total_F1(GOODB2014,3))),')\n']) ;
fprintf(['(No B) 2+3 : mean F1 = ',num2str(mean(total_F1(GOODB2014,4))),' (std = ',num2str(std(total_F1(GOODB2014,4))),')\n']) ;
fprintf(['(No B) 2+4 : mean F1 = ',num2str(mean(total_F1(GOODB2014,5))),' (std = ',num2str(std(total_F1(GOODB2014,5))),')\n']) ;
fprintf(['(No B) 3+4 : mean F1 = ',num2str(mean(total_F1(GOODB2014,6))),' (std = ',num2str(std(total_F1(GOODB2014,6))),')\n']) ;

fprintf(['(No A) 1+2 : median MAE = ',num2str(median(total_MAE(GOODA2014,1))),' (IQR = ',num2str(iqr(total_MAE(GOODA2014,1))),')\n']) ;
fprintf(['(No A) 1+3 : median MAE = ',num2str(median(total_MAE(GOODA2014,2))),' (IQR = ',num2str(iqr(total_MAE(GOODA2014,2))),')\n']) ;
fprintf(['(No A) 1+4 : median MAE = ',num2str(median(total_MAE(GOODA2014,3))),' (IQR = ',num2str(iqr(total_MAE(GOODA2014,3))),')\n']) ;
fprintf(['(No A) 2+3 : median MAE = ',num2str(median(total_MAE(GOODA2014,4))),' (IQR = ',num2str(iqr(total_MAE(GOODA2014,4))),')\n']) ;
fprintf(['(No A) 2+4 : median MAE = ',num2str(median(total_MAE(GOODA2014,5))),' (IQR = ',num2str(iqr(total_MAE(GOODA2014,5))),')\n']) ;
fprintf(['(No A) 3+4 : median MAE = ',num2str(median(total_MAE(GOODA2014,6))),' (IQR = ',num2str(iqr(total_MAE(GOODA2014,6))),')\n']) ;

fprintf(['(No A) 1+2 : mean MAE = ',num2str(mean(total_MAE(GOODA2014,1))),' (std = ',num2str(std(total_MAE(GOODA2014,1))),')\n']) ;
fprintf(['(No A) 1+3 : mean MAE = ',num2str(mean(total_MAE(GOODA2014,2))),' (std = ',num2str(std(total_MAE(GOODA2014,2))),')\n']) ;
fprintf(['(No A) 1+4 : mean MAE = ',num2str(mean(total_MAE(GOODA2014,3))),' (std = ',num2str(std(total_MAE(GOODA2014,3))),')\n']) ;
fprintf(['(No A) 2+3 : mean MAE = ',num2str(mean(total_MAE(GOODA2014,4))),' (std = ',num2str(std(total_MAE(GOODA2014,4))),')\n']) ;
fprintf(['(No A) 2+4 : mean MAE = ',num2str(mean(total_MAE(GOODA2014,5))),' (std = ',num2str(std(total_MAE(GOODA2014,5))),')\n']) ;
fprintf(['(No A) 3+4 : mean MAE = ',num2str(mean(total_MAE(GOODA2014,6))),' (std = ',num2str(std(total_MAE(GOODA2014,6))),')\n']) ;

F105_mean = mean(median(total_F1'))
F105_std = std(median(total_F1'))
MAE05_mean = mean(median(total_MAE'))
MAE05_std = std(median(total_MAE'))
%}
%}