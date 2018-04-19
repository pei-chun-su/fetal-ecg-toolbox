for i = 1:40
    x0 = aOf_c{i};
    HR_ma = 60*ones(285,1);
    %[~, ~, fbeats0, mbeats_q, R_amp, S_amp, tfrrM, HR_ma, tfrtic, t] = fbeats_extract_real(x0,x0,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1);
    [~,~, fbeats0, fbeats_q, fR_amp, fS_amp, tfrrF, HR_fe, tfrtic, t] = fbeats_extract_real(x0,x0,fs,basicTF, advTF, cepR, P, lam_curve, lam_beat, 1, HR_ma);
    if i == 32
        x0 = -x0;
        aOf_c{i} = x0;
        fbeats0 = fbeats_q;
    end
    fbeats0 = fbeats0(fbeats0>2000);fbeats0 = fbeats0(fbeats0<55000);
    [pwaves0,~,twaves0,~,~] = elgendi_pt(x0',fbeats0',55,110);
    pw0_ind = [];tw0_ind = [];qw0 = [];sw0 = [];
    
    for j = 1:length(fbeats0)
        pw0_ind =[pw0_ind;max(find(pwaves0<fbeats0(j)))];
        tw0_ind =[tw0_ind;min(find(twaves0>fbeats0(j)))];
        
        
        [~,sw0_ind] = min(x0(fbeats0(j):twaves0(tw0_ind(end))));
        sw0 = [sw0,fbeats0(j)+sw0_ind-1];
        
        [~,qw0_ind] = min(x0(pwaves0(pw0_ind(end)):fbeats0(j)));
        qw0 = [qw0,pwaves0(pw0_ind(end))+qw0_ind-1];
    end
    rwaves0_c{i} = fbeats0;pwaves0_c{i} = pwaves0; twaves0_c{i} = twaves0; swaves0_c{i} = sw0;qwaves0_c{i} =qw0;
end
save('PTSQ0_positions.mat','rwaves0_c','pwaves0_c','twaves0_c','swaves0_c','qwaves0_c');
