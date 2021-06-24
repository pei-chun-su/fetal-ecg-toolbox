
clear; close all ;
addpath(genpath('/gtmp/peichunsu/Code Archive3'))
rng(401)
for russ = [4,6,8]
for SNRdb = [20,10,5]
    
    Of_amplitude = 1/russ;
    %SNRdb = 10;
    
    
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
    Qnum_nonlocal = 20 ;% number of waveform for nonlocal median
    Qlam_curve = 10 ; % lambda for curve extraction (suggest: 10)
    Qlam_beat = 50 ; % lambda for beat tracking (suggest: 20)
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
    
    
    
    load('sim_Om.mat');
    load('sim_Of.mat');
    
    %name1 = 'Marcenko-Pastur';
    %name1 = 'Mix2';
    name1 = 'Unif[1,10]';
    %name1 = 'PaddedIdentity';
    %name1 = 'Chi10';  
    %name1 = 'Fisher3n';
    %name1 = 'Triangle';



    %name2 = 'Marcenko-Pastur';
    %name2 = 'Mix2';
    name2 = 'Mix2.2';
    %name2 = 'Unif[1,10]';
    %name2 = 'PaddedIdentity';
    %name2 = 'Chi10';
    %name2 = 'Fisher3n';
    %name2 = 'Triangle';
    method = 'imp';
    sh = 'op';

    if sh == "fro"
        err_method = 'fro';
    elseif sh == "op"
        err_method = 2;
    end

    %find pqrst locations of simulated Of as ground truth
    find_pqrst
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
    cc = 0;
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
    
    for i = [1:40]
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
        
        
        
        %student t 10/poisson mean 0/
        %{
        nn=length(aOf0);
        [Q1,~] = qr(randn(nn,nn));% modified QR decomposition
        [Q2,~] = qr(randn(nn,nn));
        [~,fT1] = Noise(nn,nn,name1,Q1);
        [~,fT2] = Noise(nn,nn,name2,Q2);
        A = Q1*fT1*Q1';
        B = Q2*fT2*Q2';
        sigma1 = sqrt(sum(diag(fT1).^2)/p);
        sigma2 = sqrt(sum(diag(fT2).^2)/n);
        A = A./sigma1; B = B./sigma2; 
        %}
        snr = 10^(SNRdb/10);
        cm=10;
        sig1 = aOf0+aOm0;
        nsigma1 = sqrt(var(sig1(:))/snr);
        N1 = trnd(cm,1,length(sig1))./(sqrt(1.25));
        sig1 = sig1+nsigma1*N1;
    
        %sig1 = awgn(sig1,SNRdb,'measured');
        sig2 = aOf0_2+aOm0_2;
        nsigma2 = sqrt(var(sig2(:))/snr);
        N2 = trnd(cm,1,length(sig2))./(sqrt(1.25));
        sig2 = sig2+nsigma2*N2;
        %sig2 = awgn(sig2,SNRdb,'measured');
        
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
        %[Om1,Om1_real] = ECG_shrinkage0_color( x01,x01_real, mbeats_p1, OptimalShrinkageOpt);   
        [Om2,Om2_real] =ECG_shrinkage( x02,x02_real, mbeats_p2, mbeats_q2, OptimalShrinkageOpt,num_nonlocal, 0);
        %[Om2,Om2_real] = ECG_shrinkage0_color( x02,x02_real, mbeats_p2, OptimalShrinkageOpt);   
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
                DMsqi_index_old = 1;
            end
            [ ~, sqi_f] = detect_bsqi(I2_orig', {'ECG'}, fs, opt, fbeats);
            bsqi_index = mean(sqi_f{1});
            
            
            
            if (bsqi_index)>(bsqi_index_old)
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
        alpha_c = [alpha_c,alpha];
        
        I2_orig = I2_orig_current;
        I2_orig_real = I2_orig_real_current;
        
        aOf00 = sqrt(1-alpha^2).*aOf0 + alpha.*aOf0_2;
        %aOf00 = filtfilt(b_lp,a_lp,aOf00);
        %aOf00 = ECG_detrend(aOf00, num_med_s, num_med_l, 1);
        Of = compute_morph_nonlocal_median(I2_orig_real, fbeats, num_nonlocal, 1000);
        Of_real = Of;
        gtbeats = aOf_ann_c{j};
        fbeats = fbeats(fbeats>2000); fbeats = fbeats(fbeats<55000);
        gtbeats = gtbeats(gtbeats>2000); gtbeats = gtbeats(gtbeats<55000);
        
        if median(aOf0(fbeats))*median(Of(fbeats))<0
            Of = -Of; Of_real = -Of_real;
        end
        
        [pwaves0_1,~,twaves0_1,~,~] = elgendi_pt(aOf00',aOf_ann_c{j}',55,110);
        [pwaves0_2,~,twaves0_2,~,~] = elgendi_pt(-aOf00',aOf_ann_c{j}',55,110);
        [pwaves1,~,twaves1,~, ~] = elgendi_pt(Of',fbeats',55,110);
        [pwaves2,~,twaves2,~, ~] = elgendi_pt(-Of',fbeats',55,110);
        
        pwaves0_1 = pwaves0_1(pwaves0_1>2000);pwaves0_1 = pwaves0_1(pwaves0_1<55000);
        pwaves0_2 = pwaves0_2(pwaves0_2>2000);pwaves0_2 = pwaves0_2(pwaves0_2<55000);
        twaves0_1 = twaves0_1(twaves0_1>2000);twaves0_1 = twaves0_1(twaves0_1<55000);
        twaves0_2 = twaves0_2(twaves0_2>2000);twaves0_2 = twaves0_2(twaves0_2<55000);
        pwaves1 = pwaves1(pwaves1>2000);pwaves1 = pwaves1(pwaves1<55000);
        pwaves2 = pwaves2(pwaves2>2000);pwaves2 = pwaves2(pwaves2<55000);
        twaves1 = twaves1(twaves1>2000);twaves1 = twaves1(twaves1<55000);
        twaves2 = twaves2(twaves2>2000);twaves2 = twaves2(twaves2<55000);
        
        tF1_1 = Bxb_compare2(twaves0_1, twaves1, 50,aOf00,Of);
        tF1_2 = Bxb_compare2(twaves0_2, twaves2, 50,-aOf00,-Of);
        if tF1_2 < tF1_1
            twaves = twaves1;
            twaves0 = twaves0_1;
        else
            twaves = twaves2;
            twaves0 = twaves0_2;
        end
        
        pF1_1 = Bxb_compare2(pwaves0_1, pwaves1, 50,aOf00,Of);
        pF1_2 = Bxb_compare2(pwaves0_2, pwaves2, 50,-aOf00,-Of);
        if pF1_2 < pF1_1
            pwaves = pwaves1;
            pwaves0 = pwaves0_1;
        else
            pwaves = pwaves2;
            pwaves0 = pwaves0_2;
        end
        
        
        
        aECG_c{cc} = sig;
        Om_c{cc} = Om;
        Of0_c{cc} = aOf00;
        Of_c{cc} = Of_real;
        fbeats0_c{cc} = gtbeats;
        fbeats_c{cc} = fbeats;
        mbeats_c{cc} = mbeats;
        pwaves0_c{cc} = pwaves0;
        pwaves_c{cc} = pwaves;
        twaves0_c{cc} = twaves0;
        twaves_c{cc} = twaves;
        
        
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
        
        
        
        
        [pF1,pMAE,pPPV,pSE,pTP,pFN,pFP] = Bxb_compare2(pwaves0, pwaves, 50,aOf00,Of);
        pF1
        
        total_pF1(cc) = pF1 ;
        total_pMAE(cc) = pMAE;
        total_pPPV(cc) = pPPV;
        total_pSE(cc) = pSE;
        total_pTP(cc) = pTP;
        total_pFN(cc) = pFN;
        total_pFP(cc) = pFP;
        %   total_pMRV(cc) = pMRV;
        
        [tF1,tMAE,tPPV,tSE,tTP,tFN,tFP] = Bxb_compare2(twaves0, twaves, 50,aOf00,Of);
        
        tF1
        %tMRV
        total_tF1(cc) = tF1 ;
        total_tMAE(cc) = tMAE;
        total_tPPV(cc) = tPPV;
        total_tSE(cc) = tSE;
        total_tTP(cc) = tTP;
        total_tFN(cc) = tFN;
        total_tFP(cc) = tFP;
        %    total_tMRV(cc) = tMRV;
        
        [PR_DR,QT_DR,ST_DR,FTQRS_DR,FPQRS_DR,FTQRS0,FTQRS,FPQRS0,FPQRS,T0_height,T_height,P0_height,P_height,R0_height,R_height,PR0,PR,QT0,QT,ST0,ST] = Bxb_compare3(gtbeats, fbeats,pwaves0,pwaves,twaves0,twaves, 50, aOf00, Of,swaves0_c{i},qwaves0_c{i},rwaves0_c{i});
        total_PR_DR(cc) = PR_DR;
        total_QT_DR(cc) = QT_DR;
        total_ST_DR(cc) = ST_DR;
        total_FTQRS_DR(cc) = FTQRS_DR;
        total_FPQRS_DR(cc) = FPQRS_DR;
        PR_DR
        
        TQRS_ref = [TQRS_ref,FTQRS0];
        TQRS_test = [TQRS_test,FTQRS];
        PQRS_ref = [PQRS_ref,FPQRS0];
        PQRS_test = [PQRS_test,FPQRS];
        Th_ref = [Th_ref,T0_height];
        Th_test = [Th_test,T_height];
        Ph_ref = [Ph_ref,P0_height];
        Ph_test = [Ph_test,P_height];
        Rh_ref = [Rh_ref,R0_height];
        Rh_test = [Rh_test,R_height];
        PR_ref = [PR_ref,PR0];
        PR_test = [PR_test,PR];
        QT_ref = [QT_ref,QT0];
        QT_test = [QT_test,QT];
        ST_ref = [ST_ref,ST0];
        ST_test = [ST_test,ST];
        
    end
    
    
    
    %mdlT = fitlm(total_FTQRS0,total_FTQRS)
    
    %mdlP = fitlm(total_FPQRS0,total_FPQRS)
    
    
    
    save(['simulation_result_',int2str(SNRdb),'db_1v',int2str(russ),'_ch2.mat'], 'total_F1','total_pF1','total_tF1',...
        'total_MAE','total_pMAE','total_tMAE','total_PR_DR','total_QT_DR',...
        'total_ST_DR','total_FTQRS_DR','total_FPQRS_DR','TQRS_ref','TQRS_test','PQRS_ref','PQRS_test',...
        'Th_ref','Th_test','Ph_ref','Ph_test','Rh_ref','Rh_test','PR_ref','PR_test','QT_ref','QT_test','ST_test','ST_ref','alpha_c',...
        'aECG_c','Om_c','mbeats_c','Of0_c' ,'Of_c','twaves_c' ,'twaves0_c','pwaves_c','pwaves0_c','fbeats_c','fbeats0_c');
    
    
end
end