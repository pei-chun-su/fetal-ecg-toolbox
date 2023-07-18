
clear all;close all;

addpath ([pwd,'/peak-detector-master'])
addpath([pwd,'/peak-detector-master/sources'])
addpath ([pwd,'/mcode'])
addpath ([pwd,'/decomposition code'])

control = ["patient104/s0306lre","patient105/s0303lre","patient116/s0302lre","patient117/s0291lre",...
    "patient117/s0292lre","patient121/s0311lre","patient122/s0312lre","patient131/s0273lre","patient150/s0287lre",...
"patient155/s0301lre","patient156/s0299lre","patient165/s0322lre","patient165/s0323lre","patient166/s0275lre",...
"patient169/s0328lre","patient169/s0329lre","patient170/s0274lre","patient172/s0304lre","patient173/s0305lre",...
"patient174/s0300lre","patient174/s0324lre","patient174/s0325lre","patient180/s0374lre",...
"patient180/s0475_re","patient180/s0476_re","patient180/s0477_re","patient180/s0490_re",...
"patient180/s0545_re","patient180/s0561_re","patient182/s0308lre","patient184/s0363lre",...
"patient185/s0336lre","patient198/s0402lre","patient198/s0415lre","patient214/s0436_re",...
"patient229/s0452_re","patient229/s0453_re","patient233/s0457_re","patient233/s0458_re",...
"patient233/s0459_re","patient233/s0482_re","patient233/s0483_re","patient234/s0460_re",...
"patient235/s0461_re","patient236/s0462_re","patient236/s0463_re","patient236/s0464_re",...
"patient237/s0465_re","patient238/s0466_re","patient239/s0467_re","patient240/s0468_re",...
"patient241/s0469_re","patient241/s0470_re","patient242/s0471_re","patient243/s0472_re",...
"patient244/s0473_re","patient245/s0474_re","patient245/s0480_re","patient246/s0478_re",...
"patient247/s0479_re","patient248/s0481_re","patient251/s0486_re","patient251/s0503_re",...
"patient251/s0506_re","patient252/s0487_re","patient255/s0491_re","patient260/s0496_re",...
"patient263/s0499_re","patient264/s0500_re","patient266/s0502_re","patient267/s0504_re",...
"patient276/s0526_re","patient277/s0527_re","patient279/s0531_re","patient279/s0532_re",...
"patient279/s0533_re","patient279/s0534_re","patient284/s0543_re","patient284/s0551_re","patient284/s0552_re"];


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
Qnum_nonlocal = 10 ;% number of waveform for nonlocal median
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
fs = 1000;             %#sampling rate
HF_CUT = 100;% high cut frequency
[b_lp,a_lp] = butter(5,HF_CUT/(fs/2),'low');
wo = 50/(1000/2);  bw = wo/35;
[b_notch,a_notch] = iirnotch(wo,bw);
wo = 60/(1000/2);  bw = wo/35;
[b_notch2,a_notch2] = iirnotch(wo,bw);
theta1 = pi/4;
theta2 = pi/4;
eta1 = 8*pi/40;
eta2 = 12*pi/40;
cc = 0;

for i = [1:39,52]
    i
    filename = char(strcat("ptbdb/",control(i)));
[aOm_info,Fs]=wfdbdesc(filename);
for j = 1
    cc = cc+1;
gap = (j-1)*510*Fs(1)+1;
gap2 = 500;
[vx,Fs,tmp] = rdsamp(filename,13,Fs(1)*gap2+gap,gap+1);
[vy,Fs,tmp] = rdsamp(filename,14,Fs(1)*gap2+gap,gap+1);
[vz,Fs,tmp] = rdsamp(filename,15,Fs(1)*gap2+gap,gap+1);
aOm = (vx*cos(theta1)+vy*sin(theta1))*cos(theta2)+vz*sin(theta2);
aOm1 = (vx*cos(eta1)+vy*sin(eta1))*cos(eta2)+vz*sin(eta2);

aOm = aOm';
aOm = filtfilt(b_lp,a_lp,aOm);
aOm = filtfilt(b_notch,a_notch,aOm);
aOm = filtfilt(b_notch2,a_notch2,aOm);
aOm = ECG_detrend(aOm,201,601,1);

aOm1 = aOm1';
aOm1 = filtfilt(b_lp,a_lp,aOm1);
aOm1 = filtfilt(b_notch,a_notch,aOm1);
aOm1 = filtfilt(b_notch2,a_notch2,aOm1);
aOm1 = ECG_detrend(aOm1,201,601,1);


aOm0 = ECG_detrend(aOm,101,101,0);
[~, ~, aOm_ann, ~, ~, ~, ~, ~, ~, ~] = mbeats_extract_real(aOm0,aOm,Fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
aOm_amp = median(aOm(aOm_ann));
aOm = aOm/aOm_amp*100;
aOm1 = aOm1/aOm_amp*100;
%[~,aOm_ann,~,~] = findrpk_elgendi(aOm',Fs);

aOm_c{cc} = aOm;
aOm1_c{cc} = aOm1;
aOm_ann_c{cc} = aOm_ann;

end
end
save('sim_Om.mat','aOm_c','aOm1_c','aOm_ann_c');


cc = 0;
for i = [40:51,53:80]
    i
    filename = char(strcat("ptbdb/",control(i)));
    [aOm_info,Fs]=wfdbdesc(filename);
    for j = 1
        cc = cc+1;
        gap = (j-1)*1010*Fs(1)+1;
        gap2 = 1000;
        [v2,Fs,tmp] = rdsamp(filename,8,Fs(1)*gap2+gap,gap+1);
        [v4,Fs,tmp] = rdsamp(filename,10,Fs(1)*gap2+gap,gap+1);
        
        aOf = v2;
        aOf1 = v4;
        
        aOf = aOf';
        aOf = filtfilt(b_lp,a_lp,aOf);
        aOf = filtfilt(b_notch,a_notch,aOf);
        aOf = filtfilt(b_notch2,a_notch2,aOf);
        aOf = ECG_detrend(aOf,201,601,1);
        aOf = resample(aOf,1,2);
        
        aOf1 = aOf1';
        aOf1 = filtfilt(b_lp,a_lp,aOf1);
        aOf1 = filtfilt(b_notch,a_notch,aOf1);
        aOf1 = filtfilt(b_notch2,a_notch2,aOf1);
        aOf1 = ECG_detrend(aOf1,201,601,1);
        aOf1 = resample(aOf1,1,2);
        
        aOf0 = ECG_detrend(aOf,101,101,0);
        [~, aOf, aOf_ann, ~, ~, ~, ~, ~, ~, ~] = mbeats_extract_real(aOf0,aOf,Fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
        aOf_amp = median(aOf(aOf_ann));
        aOf = aOf/aOf_amp*100;
        aOf1 = aOf1/aOf_amp*100;
        %[~,aOm_ann,~,~] = findrpk_elgendi(aOm',Fs);
        
        aOf_c{cc} = aOf;
        aOf1_c{cc} = aOf1;
        aOf_ann_c{cc} = aOf_ann;
        
    end
end
save('sim_Of.mat','aOf_c','aOf1_c','aOf_ann_c');

%{
for i = 1:80
    i
    filename = char(strcat("ptbdb/",control(i)));
    [aOm_info,Fs]=wfdbdesc(filename);
    for j = 1
        cc = cc+1;
        gap = (j-1)*60*Fs(1)+1;
        gap2 = 230;
        [vx,Fs,tmp] = rdsamp(filename,13,Fs(1)*gap2+gap,gap+1);
        [vy,Fs,tmp] = rdsamp(filename,14,Fs(1)*gap2+gap,gap+1);
        [vz,Fs,tmp] = rdsamp(filename,15,Fs(1)*gap2+gap,gap+1);
        aOm = (vx*cos(theta1)+vy*sin(theta1))*cos(theta2)+vz*sin(theta2);
        aOm1 = (vx*cos(eta1)+vy*sin(eta1))*cos(eta2)+vz*sin(eta2);
        
        aOm = aOm';
        aOm = filtfilt(b_lp,a_lp,aOm);
        aOm = filtfilt(b_notch,a_notch,aOm);
        aOm = filtfilt(b_notch2,a_notch2,aOm);
        aOm = ECG_detrend(aOm,201,601,1);
        
        aOm1 = aOm1';
        aOm1 = filtfilt(b_lp,a_lp,aOm1);
        aOm1 = filtfilt(b_notch,a_notch,aOm1);
        aOm1 = filtfilt(b_notch2,a_notch2,aOm1);
        aOm1 = ECG_detrend(aOm1,201,601,1);
        
        
        aOm0 = ECG_detrend(aOm,101,101,0);
        [~, ~, aOm_ann, ~, ~, ~, ~, ~, ~, ~] = mbeats_extract_real(aOm0,aOm,Fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
        aOm_amp = median(aOm(aOm_ann));
        aOm = aOm/aOm_amp*100;
        aOm1 = aOm1/aOm_amp*100;
        %[~,aOm_ann,~,~] = findrpk_elgendi(aOm',Fs);
        
        aOm_c{cc} = aOm;
        aOm1_c{cc} = aOm1;
        aOm_ann_c{cc} = aOm_ann;
        
    end
end
save('arry_sim_Om.mat','aOm_c','aOm1_c','aOm_ann_c');


for i =[3,5,10,11,15,18,21 ,26, 27, 30, 31, 32, 33,34,37,38,39,41,45,47]
    filename = ['mitdb/',num2str(sub(i))];
    [aOf_info,Fs]=wfdbdesc(filename);
    for j = [2:5]
        [i,j]
        cc = cc+1;
        gap = (j-1)*115*1.6;
        gap2 = j*115*1.6;
        [aOf,Fs,tmp] = rdsamp(filename,1,Fs(1)*gap2,Fs(1)*gap+1);
        [aOf1,Fs,tmp] = rdsamp(filename,2,Fs*gap2,Fs*gap+1);
        
        aOf = resample(aOf,1000,1.6*Fs)';
        aOf1 = resample(aOf1,1000,1.6*Fs)';
        
        aOf = filtfilt(b_lp,a_lp,aOf);
        aOf = filtfilt(b_notch,a_notch,aOf);
        aOf = filtfilt(b_notch2,a_notch2,aOf);
        aOf = ECG_detrend(aOf,101,301,1);
        
        aOf1 = filtfilt(b_lp,a_lp,aOf1);
        aOf1 = filtfilt(b_notch,a_notch,aOf1);
        aOf1 = filtfilt(b_notch2,a_notch2,aOf1);
        aOf1 = ECG_detrend(aOf1,101,301,1);
        
     
        [aOf_ann,aOf_type] = rdann(filename,'atr',1,Fs*gap2,Fs*gap+1);
        aOf_ann = aOf_ann-Fs*gap;
        aOf_ann(aOf_type == '~') = [];
        aOf_ann = round(aOf_ann*1000/(1.6*Fs));
        aOf1_ann = aOf_ann;
        
        SearchLen = 48;
        aOf_ann_plus = [];
        aOf_ann_minus = [];
        for ii = 1:length(aOf_ann)
            [~, idx] = max(aOf(max([aOf_ann(ii)-SearchLen 1]):min([aOf_ann(ii)+SearchLen length(aOf)]))) ;
            aOf_ann_plus = [aOf_ann_plus,max(aOf_ann(ii)-SearchLen,1)+idx-1] ;
        end
        
        for ii = 1:length(aOf_ann)
            [~, idx] = max(-aOf(max([aOf_ann(ii)-SearchLen 1]):min([aOf_ann(ii)+SearchLen length(aOf)]))) ;
            aOf_ann_minus = [aOf_ann_minus,max(aOf_ann(ii)-SearchLen,1)+idx-1] ;
        end
        
        if abs(median(aOf(aOf_ann_plus)))> abs(median(aOf(aOf_ann_minus)))
            aOf_ann = aOf_ann_plus;
        else
            aOf_ann = aOf_ann_minus;
        end
        
        SearchLen = 48;
        aOf1_ann_plus = [];
        aOf1_ann_minus = [];
        for ii = 1:length(aOf1_ann)
            [~, idx] = max(aOf1(max([aOf1_ann(ii)-SearchLen 1]):min([aOf1_ann(ii)+SearchLen length(aOf1)]))) ;
            aOf1_ann_plus = [aOf1_ann_plus,max(aOf1_ann(ii)-SearchLen,1)+idx-1] ;
        end
        
        for ii = 1:length(aOf1_ann)
            [~, idx] = max(-aOf1(max([aOf1_ann(ii)-SearchLen 1]):min([aOf1_ann(ii)+SearchLen length(aOf1)]))) ;
            aOf1_ann_minus = [aOf1_ann_minus,max(aOf1_ann(ii)-SearchLen,1)+idx-1] ;
        end
        
        if abs(median(aOf1(aOf1_ann_plus)))> abs(median(aOf1(aOf1_ann_minus)))
            aOf1_ann = aOf1_ann_plus;
        else
            aOf1_ann = aOf1_ann_minus;
        end
        
        aOf_ann = aOf_ann(aOf_ann>0);aOf_ann = aOf_ann(aOf_ann<=length(aOf));
        aOf1_ann = aOf1_ann(aOf1_ann>0);aOf1_ann = aOf1_ann(aOf1_ann<=length(aOf1));
        
        aOf_amp = abs(median(aOf(aOf_ann)));
        aOf1_amp = abs(median(aOf1(aOf1_ann)));
        aOf = aOf/aOf_amp*100;
        aOf1 = aOf1/aOf_amp*100;
        aOf_c{cc} = aOf;
        aOf1_c{cc} = aOf1;
        aOf_ann_c{cc} = aOf_ann;
        aOf1_ann_c{cc} = aOf1_ann;
    end
end

save('arry_sim_Of.mat','aOf_c','aOf_ann_c','aOf1_c','aOf1_ann_c');
%}
%}