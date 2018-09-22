function Tend = detect_Tend_Laguna(ECG,Rpeaks,Tpeaks,fs)
RRI = diff(Rpeaks);
RRI = [RRI(1),RRI];
MaximalQTp = round(quantile(median(RRI),0.95)/2);
Twin = round(fs * 0.2);
x0 = smooth(ECG,round(fs*0.03));
Tend = [];
Tpeaks = Tpeaks(Tpeaks>MaximalQTp);
for i = 1:length(Tpeaks)
    pqrst = x0(Tpeaks(i)-(MaximalQTp:-1:1));
    pqrst_diff = abs(diff(pqrst));
    dermax = max(pqrst_diff);
    if Tpeaks(i)+Twin-1 > length(x0)
        tw = x0(Tpeaks(i):end);
    else
        tw = x0(Tpeaks(i):(Tpeaks(i)+Twin-1));
    end
    tECGDER = abs(diff(tw));
    [pk,t_pk] = max(tECGDER);
    par = abs(pk*10/dermax);
    
    if par<=0.13
        K = 4;
    elseif (par >0.13)&&(par<=0.20)
        K = 5;
    elseif (par >0.20)&&(par<=0.41)
        K = 6;
    else
        K = 7;
    end
    
    TH = pk/K;
    tt = find(tECGDER<TH);
    if sum(tt>t_pk)==0
      continue;
    else
      tt = tt(tt>t_pk); tt = tt(1);
    end
    Tend = [Tend,(Tpeaks(i)+tt-1)];
end


end