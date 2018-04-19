
clear; close all ;
for russ = 4
    
    
    Of_amplitude = 1/russ;
    SNRdb = 20;
    
    addpath ([pwd,'/peak-detector-master'])
    addpath([pwd,'/peak-detector-master/sources'])
    addpath ([pwd,'/mcode'])
    addpath ([pwd,'/decomposition code'])
    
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
    
    basicTF.win = 500; %4096;
    basicTF.hop = 20; %441;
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
    
    Qnum_med = 101 ; % length of median filter (suggest: 101)
    Qnum_nonlocal = 25 ;% number of waveform for nonlocal median
    Qlam_curve = 10 ; % lambda for curve extraction (suggest: 10)
    Qlam_beat = 20 ; % lambda for beat tracking (suggest: 20)
    Qwin = 500 ; % window size (suggest: 1000)
    
    num_med = Qnum_med(1) ;
    num_nonlocal = Qnum_nonlocal(1) ;
    lam_curve = Qlam_curve(1) ;
    lam_beat = Qlam_beat(1) ;
    win = Qwin(1) ;
    num_tap = 1 ;
    
    
    disp([num_med num_nonlocal lam_curve lam_beat]) ;
    
    num_med_l = 601;
    num_med_s = 201;
    num_med_s2 = 400;
    alphaN = 7;
    OptimalShrinkageOpt = 'op';
    beta = 0.2;
    PAIRidx = 0 ;
    MaximalQT = 500;
    awl = 6;
    bwl = 0;
    swl = 100;
    kwl = 50;
    gwl = 10;
    if_morph=1;
    sig_c = {};
    x_ind_c = {};
    
    
    fs = 1000;             %#sampling rate
    HF_CUT = 100;% high cut frequency
    [b_lp,a_lp] = butter(5,HF_CUT/(fs/2),'low');
    wo = 50/(1000/2);  bw = wo/35;
    [b_notch,a_notch] = iirnotch(wo,bw);
    wo = 60/(1000/2);  bw = wo/35;
    [b_notch2,a_notch2] = iirnotch(wo,bw);
    
    
    
    load('arry_sim_Om.mat');
    load('arry_sim_Of.mat');
    
    %load('PTSQ0_positions.mat');
    aECG_c = [];
    Om_c = [];
    Of_c = [];
    sim_mbeats_c = {};
    sim_mbeats_q_c = {};
    sim_fbeats_c = {};
    sim_fbeats_q_c = {};
    sim_x0_RS_c = {};
    sim_x0_amp_c = {};
    sim_I2_RS_c = {};
    sim_I2_amp_c = {};
    total_FTQRS0 = {};
    total_FTQRS = {};
    total_FPQRS0 = {};
    total_FPQRS = {};
    aOm0_c = {};
    aOf0_c = {};
    alpha_c = [];
    
    TQRS_ref = [];
    TQRS_test = [];
    PQRS_ref = [];
    PQRS_test = [];
    Th_ref = [];
    Th_test = [];
    Ph_ref = [];
    Ph_test = [];
    Rh_ref = [];
    Rh_test = [];
    PR_ref = [];
    PR_test = [];
    QT_ref = [];
    QT_test = [];
    ST_ref = [];
    ST_test = [];
    
    cc = 0;
    arry_ind = [21:5:220,22:5:220];
    for i =[6,16,30,34,72,80]%[1:51,53:80]
        j = i;
        %Assign signals to 2 channels
        fprintf([int2str(i), ',' int2str(j) '\n']);
        cc = cc+1;
        aOm0 = aOm_c{i};
        aOm0_2 = aOm1_c{i};
        aOf0 = aOf_c{j};
        aOf0_2 = aOf1_c{j};
        
        aOf0 = Of_amplitude*aOf0;
        aOf0_2 = Of_amplitude*aOf0_2;
        
        sig1 = aOf0+aOm0;
        sig1 = awgn(sig1,SNRdb,'measured');
        sig2 = aOf0_2+aOm0_2;
        sig2 = awgn(sig2,SNRdb,'measured');
        
        % Fusion of mbeats from linear combinations
        alpha_ind = ([1:alphaN*2]-alphaN)./alphaN;
        alpha_sig_c = {};
        alpha_mbeats_c = {};
        
        for (k = 1:length(alpha_ind))
            alpha = alpha_ind(k);
            sig = sqrt(1-alpha^2).*sig1 + alpha .* sig2;
            sig_filt = filtfilt(b_lp,a_lp,sig);
            x0 = ECG_detrend(sig_filt, 101, num_med_l, 0); % Without Morphology
            x0_real = ECG_detrend(sig_filt, num_med_s, num_med_l, 1); % With Morphology
            %% Compute mbeats
            [x0, x0_real,mbeats, mbeats_q, R_amp, S_amp, tfrrM, HR_ma, tfrtic, t] = mbeats_extract_real(x0,x0_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
            x0_amp = [R_amp,  S_amp];
            x0_RS = median(mbeats_q-mbeats);
            alpha_sig_c{k} = sig;
            alpha_mbeats_c{k} = mbeats;
        end
        
        mbeats = fusion_mbeats(alpha_mbeats_c,alpha_sig_c,fs); % Fusion mbeats
        RRI = diff(mbeats); RRI = [RRI(1),RRI];
        HR_ma = interp1(mbeats, 60*fs./RRI, 1:200:length(x0),'nearest','extrap') ;
        HR_ma = round(HR_ma);
        HR_ma(HR_ma<0) = 0;
        
        sig1_filt = filtfilt(b_lp,a_lp,sig1);
        x01 = ECG_detrend(sig1_filt, 101, num_med_l, 0);
        x01_real = ECG_detrend(sig1_filt, num_med_s, num_med_l, 1);
        
        sig2_filt = filtfilt(b_lp,a_lp,sig2);
        x02 = ECG_detrend(sig2_filt, 101, num_med_l, 0);
        x02_real = ECG_detrend(sig2_filt, num_med_s, num_med_l, 1);
        
        [mbeats_p1, mbeats_q1, R_amp1, S_amp1,Po1] = mbeats_modify(x01_real,mbeats); % Relocate mbeats at peaks
        [mbeats_p2, mbeats_q2, R_amp2, S_amp2,Po2] = mbeats_modify(x02_real,mbeats);
        
        x01 = x01*Po1; x01_real = x01_real*Po1;sig1 = sig1*Po1;aOm0 = aOm0*Po1;aOf0 = aOf0*Po1;
        x02 = x02*Po2; x02_real = x02_real*Po2;sig2 = sig2*Po2;aOm0_2 = aOm0_2*Po2;aOf0_2 = aOf0_2*Po2;
        
        
        [Om1,Om1_real] =ECG_shrinkage( x01,x01_real, mbeats_p1, mbeats_q1, OptimalShrinkageOpt,num_nonlocal, 0);
        [Om2,Om2_real] =ECG_shrinkage( x02,x02_real, mbeats_p2, mbeats_q2, OptimalShrinkageOpt,num_nonlocal, 0);
        
        I2_orig1 = x01_real - Om1_real;
        I2_orig2 = x02_real - Om2_real;
        
        % Linear combination and use sqi to find best channel
        for k = 1:length(alpha_ind)
            alpha = alpha_ind(k);
            I2_orig = sqrt(1-alpha^2).*I2_orig1 + alpha .* I2_orig2;
            I2_orig = filtfilt(b_lp,a_lp,I2_orig);
            I2_orig_real = I2_orig;
            I2_orig = ECG_detrend(I2_orig, 101,num_med_l, 0);
            %% Find fetal IHR
            [I2_orig,I2_orig_real, fbeats, fbeats_q, fR_amp, fS_amp, tfrrF, HR_fe, tfrtic, t] = fbeats_extract_real(I2_orig,I2_orig_real,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1, HR_ma);
            
            if k == 1
                bsqi_index_old = -inf;
                
            end
            [ ~, sqi_f] = detect_bsqi(I2_orig', {'ECG'}, fs, opt, fbeats);
            bsqi_index = mean(sqi_f{1});
            
            
            if (bsqi_index>bsqi_index_old)
                alpha_current = alpha ;
                bsqi_index_old = bsqi_index;
                fbeats_current = fbeats;
                fbeats_q_current = fbeats_q;
                I2_orig_current = I2_orig;
                I2_orig_real_current = I2_orig_real;
            end
            
            
            
            
            
            
            
        end
        
        alpha = alpha_current ;
        sig = sqrt(1-alpha^2).*sig1 + alpha .* sig2;
        sig_filt = filtfilt(b_lp,a_lp,sig);
        x0_real = ECG_detrend(sig_filt, num_med_s, num_med_l, 1); % With Morphology
        Om = sqrt(1-alpha^2).*Om1_real + alpha .* Om2_real;
        fbeats = fbeats_current;
        fbeats_q = fbeats_q_current;
        I2_orig = I2_orig_current;
        I2_orig_real = I2_orig_real_current;
        
        alpha_c = [alpha_c,alpha];
        
        gtbeats = aOf_ann_c{j};
        Of = compute_morph_nonlocal_median(I2_orig_real, fbeats, num_nonlocal, 1000);
        Of_real = Of;
        fbeats = fbeats(fbeats>2000); fbeats = fbeats(fbeats<113000);
        fbeats_q = fbeats_q(fbeats_q>2000); fbeats_q = fbeats_q(fbeats_q<113000);
        gtbeats = gtbeats(gtbeats>2000); gtbeats = gtbeats(gtbeats<113000);
        
        
        aOf00 = sqrt(1-alpha^2).*aOf0 + alpha.*aOf0_2;
        
        
        [F1,~,~,~,~,~,~] = Bxb_compare2(gtbeats, fbeats, 50, aOf00,aOf00);
        [F1_q,~,~,~,~,~,~] = Bxb_compare2(gtbeats, fbeats_q, 50, aOf00,aOf00);
        I2_orig = I2_orig_current;
        I2_orig_real = I2_orig_real_current;
        if F1_q>F1
            [fbeats_q,fbeats]= deal(fbeats,fbeats_q);
            I2_orig = -I2_orig; I2_orig_real = -I2_orig_real;
        end
        
        
        
        %aOf00 = filtfilt(b_lp,a_lp,aOf00);
        %aOf00 = ECG_detrend(aOf00, num_med_s, num_med_l, 1);
        
        
        if median(aOf00(fbeats))*median(Of(fbeats))<0
            Of = -Of; Of_real = -Of_real;
        end
        
        
        aOm0_c{cc} = [aOm0;aOm0_2];
        aOf0_c{cc} = [aOf0;aOf0_2];
        sig_c{cc} = [sig1;sig2];
        mbeats_c{cc} = mbeats;
        fbeats_c{cc} = fbeats;
        
        Om_c{cc} = Om;
        Of_c{cc} = I2_orig_real;
        fbeats0_c{cc} = gtbeats;
        
        
        
        
        [F1,MAE,PPV,SE,TP,FN,FP] = Bxb_compare2(gtbeats, fbeats, 50, aOf00,Of);
        
        F1
        %MRV
        total_F1(cc) = F1 ;
        total_MAE(cc) = MAE;
        total_PPV(cc) = PPV;
        total_SE(cc) = SE;
        total_TP(cc) = TP;
        total_FN(cc) = FN;
        total_FP(cc) = FP;
        %total_MRV(cc) = MRV;
        
        
        
        
    end
    
    
    
    %mdlT = fitlm(total_FTQRS0,total_FTQRS)
    
    %mdlP = fitlm(total_FPQRS0,total_FPQRS)
    
    
    
    save(['simulation_result_',int2str(SNRdb),'db_1v',int2str(russ),'_ch2_arry.mat'],...
        'total_F1','total_MAE', 'alpha_c','sig_c','aOm0_c','aOf0_c','Om_c','mbeats_c','Of_c','fbeats_c','fbeats0_c');
    
    
    
    
end