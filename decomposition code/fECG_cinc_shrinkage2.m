clear; close all ;


DBfolder = 'D:/Duke/fECG/set-a-text/set-a-text' ;
%DBfolder = 'D:\Duke\fECG\set-a\set-a';

%============================================
%% setup the parameters
sig_n = 75;
basicTF.win = 500;
basicTF.hop = 20;
basicTF.fs = 100;
basicTF.fr = 0.02;
basicTF.feat = 'SST11';
advTF.num_tap = 1;
advTF.win_type = 'Flattop'; %{'Gaussian','Thomson','multipeak','SWCE'}; %}
advTF.Smo = 0;
advTF.Rej = 0;
advTF.ths = 1E-6;
advTF.HighFreq = 10/100;
advTF.LowFreq = 0.5/100;
advTF.lpc = 0;
cepR.g = 0.3;
cepR.Tc=0;
P.num_s = 1;
P.num_c = 1;

Qnum_med = [201,101] ; % length of median filter (suggest: 101)
Qnum_nonlocal = 5 ;% number of waveform for nonlocal median
Qlam_curve = 10 ; % lambda for curve extraction (suggest: 10)
Qlam_beat = 50 ; % lambda for beat tracking (suggest: 20)
Qwin = 500 ; % window size (suggest: 1000)

num_shr = 10;
shr_nb_opt = 2;
shr_opt = 2;
num_med_l = Qnum_med(1) ;
num_med_s = Qnum_med(2) ;
num_nonlocal = Qnum_nonlocal(1) ;
lam_curve = Qlam_curve(1) ;
lam_beat = Qlam_beat(1) ;
win = Qwin(1) ;
num_tap = 1 ;

fs = 1000;             %#sampling rate
HF_CUT = 70;% high cut frequency
[b_lp,a_lp] = butter(5,HF_CUT/(fs/2),'low'); %used to filter signal,preprocessing
base_win =  basicTF.win;





total_F1 = zeros(sig_n,4);
total_MAE = zeros(sig_n,4);
total_PPV = zeros(sig_n,4);
total_SE = zeros(sig_n,4);
total_time = zeros(sig_n,4);
total_swap = zeros(sig_n,4);
error_count = 0;


TTT  = tic ;
figure1 = figure;
figure2 = figure;
figure3 = figure;
figure4 = figure;
figure5 = figure;
%% 75 subjects in the CinC2013 database
for (sub_i = 13)
    
    disp(sub_i)
    FILENAME = ['/a' sprintf('%02d',sub_i)] ;
    recorddata = readtable([DBfolder '/a' sprintf('%02d',sub_i) '.csv']);
    recorddata = recorddata{2:end,:};
    index = find(strcmp(recorddata, '-'));
    recorddata(index) = {'-32768'};
    recorddata = sprintf('%s ', recorddata{:});
    recorddara = sscanf(recorddata, '%f');
    recorddata = reshape(recorddara,[60000,5]);
    recorddata = recorddata(:,2:end);
    %recorddata = csvread([DBfolder '/a' sprintf('%02d',sub_i) '.csv'],2,2);
    %load([DBfolder FILENAME '.mat']) ;
    recorddata = recorddata';
    [ann0] = load([DBfolder '/' FILENAME '.fqrs.txt']);
    
    for ch_i = 1:4
        %polarity = 1;
        tic;
        sig_cha_1 = recorddata(ch_i,:) ;
        basicTF.win = base_win;
        %% correct data error
        tmp = find(sig_cha_1~=-32768) ;
        sig_cha_1 = interp1(tmp, sig_cha_1(tmp), [1:length(sig_cha_1)],'pchip','extrap') ;
        
        %% apply the low pass filter
        sig_cha_1 = filtfilt(b_lp,a_lp,sig_cha_1);
        
        %% remove the trend
        x0 = sig_cha_1 ;
        x00 = sig_cha_1 - medfilt2(sig_cha_1,[1,num_med_s]);
        
        x0trend_l = medfilt2(x0, [1, num_med_l]);
        x0trend_s = medfilt2(x0, [1, num_med_s]); %0.1 sec
        x0trend_s_smooth = smooth(x0trend_s,10,'loess')';
        x0trend_l_smooth = smooth(x0trend_l,10,'loess')';
        x0trend =  2.*x0trend_l_smooth - x0trend_s_smooth;
        x0 = x0 - x0trend;
        
       
        
        swap = 0;
        %x1 = resample(x0,1,10);
        x1 = resample(x00,1,10);
        
        %% the provided annotation
        ann = round((ann0+5)/10);
        
        %% run de-shape
        gg = log(1+abs(x1)) ; gg = gg-mean(gg);
        %gg = x1;gg = gg-mean(gg);
        [~, ~, ~, tfrrM, rtfrM, ~, tfrtic, t] = CFPH(gg, basicTF, advTF, cepR, P);
        
        HR_ma = Extract_mhr(tfrrM, basicTF, lam_curve);
        HR_ma2 = interp1(200:200:60000, HR_ma, 1:60000,'pchip','extrap') ;
        
        %% Get maternal R peaks by the beat tracking
        mlocsf1p = beat_simple(x1, 100, HR_ma2.*basicTF.fr, lam_beat);
        mlocsf1q = beat_simple(-x1, 100, HR_ma2.*basicTF.fr, lam_beat);
        
        
        %% determine the polarityplo
        if abs(median(x1(mlocsf1p))) > abs(median(x1(mlocsf1q)))
            Po = 1 ; mlocsf1 = mlocsf1p ;
        else
            Po = -1 ; mlocsf1 = mlocsf1q ;
        end
        x1 = Po.*x1 ;
        x0 = Po.*x0 ;
        
        %polarity = polarity*Po;
        %% apply physiological knowledge to do the filtration
        mlocsf1 = RRconstraint(mlocsf1, x1, 100, 0.25);
        
        %% prepare from the nonlocal median
        x_up = x00;
        
        %% correct the R peak locations
        mlocsf = round(mlocsf1*10);
        mbeats = [];
        SearchLen = round(48./mean(HR_ma2*basicTF.fr)) ;
        for ii = 1:length(mlocsf)
            [~, idx] = max(x_up(max([mlocsf(ii)-SearchLen 1]):min([mlocsf(ii)+SearchLen length(x_up)]))) ;
            mbeats(ii) = mlocsf(ii)-SearchLen+idx-1 ;
        end
        
        %% apply the nonlocal median
        Om = compute_morph_nonlocal_median(x0, mbeats, num_nonlocal, 1000) ;
        %[~,~,Om] =  fECG_shrinkage_and_nlm(mbeats,x_up,shr_opt, num_shr, num_nonlocal);
        mbeats = mbeats(mbeats>0); mbeats = mbeats(mbeats<60000);
        
        %% Remove maternal ECG waveforms
        %% polarization is applied
        %% get the rough fECG
        I2_orig = x0 - Om ;
        
        
        %% Find fetal IHR
        basicTF.win = round(win*1/2);;
        
        I2 = filtfilt(b_lp,a_lp,I2_orig);  %%add lowpass filter
        
        I2trend_s = medfilt2(I2, [1, num_med_s]); %0.1 sec
        I2trend_s_smooth = smooth(I2trend_s,10,'loess')';
        I2trend_l = medfilt2(I2, [1, num_med_l]); %0.1 sec
        I2trend_l_smooth = smooth(I2trend_l,10,'loess')';
        I2 = I2 +I2trend_s_smooth - 2.*I2trend_l_smooth;
        
        %I2 = I2/100;
        %I2_orig = I2;%**********************
        I2 = resample(I2,1,10);
        %gg = log(1+abs(I2));
        gg = I2;
        gg = gg-mean(gg);
        %% apply the de-shape on the rough fECG to get the fetal HR
        [~, ~, ~, tfrrF, rtfrF, ~, tfrtic, t] = CFPH(gg, basicTF, advTF, cepR, P);
        
        
        
        %% supress the possible residure of the mECG
        for ti = 1:size(tfrrF, 2)
            idx = [round(HR_ma(ti)*0.94):round(HR_ma(ti)*1.06)] ;
            tfrrF(idx, ti) = tfrrF(idx, ti)/10 ;
        end
        
        HR_fe = Extract_fhr(tfrrF, basicTF, lam_curve);
        HR_fe3 = interp1(200:200:60000, HR_fe, 1:60000,'pchip','extrap') ;
        
        
        %% apply the beat tracking to get the fetal HR
        flocsf1p = beat_simple(I2, 100, HR_fe3.*basicTF.fr, lam_beat);
        flocsf1q = beat_simple(-I2, 100, HR_fe3.*basicTF.fr, lam_beat);
        
        %% get the fetal polarity
        if abs(median(I2(flocsf1p))) > abs(median(I2(flocsf1q)))
            Po = 1 ; flocsf = flocsf1p ;
        else
            Po = -1 ; flocsf = flocsf1q ;
            fprintf('\t\t*** reverse the fetal pole\n') ;
        end
        
        I2 = Po.*I2;
        I2_orig = Po.*I2_orig ;
        Om = Po*Om;
        %polarity = Po*polarity;
        flocsf = RRconstraint(flocsf, I2, 100, 0.25);
        
        
        %% Getting fetal ECG waveforms from nonlocal median (be careful about polarity)
        I2 = I2_orig ; % 1000 Hz
        
        %% correct the fetal R peak location again
        flocsf = round(flocsf*10/1);
        fbeats = [];
        for ii = 1:length(flocsf)
            [~, idx] = max(I2(max([1 flocsf(ii)-48]):min([flocsf(ii)+48 length(I2)])));
            fbeats(ii) = flocsf(ii)-48+idx-1;
        end
        
        
        %% apply the nonlocal Euclidean median again
        %[~,~,Of] =  fECG_shrinkage_and_nlm(fbeats,I2,shr_nb_opt, num_shr, num_nonlocal);
        Of = compute_morph_nonlocal_median(I2, fbeats, num_nonlocal, 1000);
        
        clear Ot tempb
        gtbeats = ann0;
        
        %% remove the boundary for the final evaluation
        fbeats = fbeats(fbeats>2000); fbeats = fbeats(fbeats<58000);
        gtbeats = gtbeats(gtbeats>2000); gtbeats = gtbeats(gtbeats<58000);
        
        %Om = Om*polarity; Of = Of*polarity; I2_orig = I2_orig*polarity;
        
        [F1,MAE,PPV,SE,TP,FN,FP] = Bxb_compare(gtbeats, fbeats, 50);
        F1
        total_F1(sub_i, ch_i) = F1 ;
        total_MAE(sub_i, ch_i) = MAE;
        total_PPV(sub_i, ch_i) = PPV;
        total_SE(sub_i, ch_i) = SE;
        total_TP(sub_i, ch_i) = TP;
        total_FN(sub_i, ch_i) = FN;
        total_FP(sub_i, ch_i) = FP;
        total_time(sub_i, ch_i) = toc;
        total_swap(sub_i, ch_i) = swap;
        %{
        figure(figure1);
        subplot(2,2,ch_i);
        plot(mbeats(2:end),10*basicTF.fs./diff(mbeats),fbeats(2:end),10*basicTF.fs./diff(fbeats));
        legend('IHRM','IHRF');
        title(['a' int2str(sub_i) int2str(ch_i)]);
        xlim([0 max(mbeats(end),fbeats(end))]);
        ylim([0 10]);
        
        
             figure(figure4);
        subplot(2,2,ch_i);
        l = round(length(recorddata)/10);
        s = 1;
        plot((s:l)/1000,(recorddata(ch_i,s:l)-mean(recorddata(ch_i,s:l))+3));hold on;
        plot((s:l)/1000,(sig_cha_1(s:l)+2));hold on;
        plot((s:l)/1000,(Om(s:l)+1));hold on;
        plot((s:l)/1000,Of(s:l));hold off;
        xlabel('time(s)')
        legend('Original','detrend', 'Om' ,'Of');
        
        figure(figure2);
        subplot(2,2,ch_i);
        imageSQ(t/100, tfrtic*basicTF.fs, tfrrM, .995) ;colormap(1-gray); hold on;
        hold on; plot(t/100, HR_ma/60,'r'); hold off;
        xlabel('time(sec)')
        ylabel('Hz')
        axis tight
        title(['a' int2str(sub_i) int2str(ch_i)]);
        %colorbar;
        
        figure(figure3);
        subplot(2,2,ch_i);
        imageSQ(t/100, tfrtic*basicTF.fs, tfrrF, .995) ;colormap(1-gray);
        hold on; plot(t/100, HR_fe/60,'r'); hold off;
        xlabel('time(sec)')
        ylabel('Hz')
        axis tight
        title(['a' int2str(sub_i) int2str(ch_i)]);
        %colorbar;
        %}
    end
    %saveas(figure2,[FILENAME(2:end),'_tfrrM.png']);
    %saveas(figure3,[FILENAME(2:end),'_tfrrF.png']);
end





BADAndreotti2014 = [54] ;
GOODA2014 = setdiff([1:sig_n],BADAndreotti2014) ;
BADBehar2014 = [33 38 47 52 54 71 74] ;
GOODB2014 = setdiff([1:sig_n], BADBehar2014) ;

CH = []; for ii=1:sig_n; [a,b]=sort(total_F1(ii,:),'descend'); CH=[CH b(1)]; end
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


fprintf(['(No A) 1 : median F1 = ',num2str(median(total_F1(GOODA2014,1))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,1))),')\n']) ;
fprintf(['(No A) 2 : median F1 = ',num2str(median(total_F1(GOODA2014,2))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,2))),')\n']) ;
fprintf(['(No A) 3 : median F1 = ',num2str(median(total_F1(GOODA2014,3))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,3))),')\n']) ;
fprintf(['(No A) 4 : median F1 = ',num2str(median(total_F1(GOODA2014,4))),' (IQR = ',num2str(iqr(total_F1(GOODA2014,4))),')\n']) ;

fprintf(['(No A) 1 : mean F1 = ',num2str(mean(total_F1(GOODA2014,1))),' (std = ',num2str(std(total_F1(GOODA2014,1))),')\n']) ;
fprintf(['(No A) 2 : mean F1 = ',num2str(mean(total_F1(GOODA2014,2))),' (std = ',num2str(std(total_F1(GOODA2014,2))),')\n']) ;
fprintf(['(No A) 3 : mean F1 = ',num2str(mean(total_F1(GOODA2014,3))),' (std = ',num2str(std(total_F1(GOODA2014,3))),')\n']) ;
fprintf(['(No A) 4 : mean F1 = ',num2str(mean(total_F1(GOODA2014,4))),' (std = ',num2str(std(total_F1(GOODA2014,4))),')\n']) ;

fprintf(['(No B) 1 : median F1 = ',num2str(median(total_F1(GOODB2014,1))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,1))),')\n']) ;
fprintf(['(No B) 2 : median F1 = ',num2str(median(total_F1(GOODB2014,2))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,2))),')\n']) ;
fprintf(['(No B) 3 : median F1 = ',num2str(median(total_F1(GOODB2014,3))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,3))),')\n']) ;
fprintf(['(No B) 4 : median F1 = ',num2str(median(total_F1(GOODB2014,4))),' (IQR = ',num2str(iqr(total_F1(GOODB2014,4))),')\n']) ;

fprintf(['(No B) 1 : mean F1 = ',num2str(mean(total_F1(GOODB2014,1))),' (std = ',num2str(std(total_F1(GOODB2014,1))),')\n']) ;
fprintf(['(No B) 2 : mean F1 = ',num2str(mean(total_F1(GOODB2014,2))),' (std = ',num2str(std(total_F1(GOODB2014,2))),')\n']) ;
fprintf(['(No B) 3 : mean F1 = ',num2str(mean(total_F1(GOODB2014,3))),' (std = ',num2str(std(total_F1(GOODB2014,3))),')\n']) ;
fprintf(['(No B) 4 : mean F1 = ',num2str(mean(total_F1(GOODB2014,4))),' (std = ',num2str(std(total_F1(GOODB2014,4))),')\n']) ;
