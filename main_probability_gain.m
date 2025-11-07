clear
%close all

ct = 50000;
snr=1;
Mvec=[1:5];
D = 10;
height = 3; %d 
snrvec = [0:5 : 30];
sigmanoise = 10^(-12);
M=2;
f = 28e9; % 28 GHz
c = 3e8; % speed of light
lambda = c/f; % free space wavelength 
eta = (c/4/pi/f)^2;
D_leng =1*D; 
phivec = [0.001 0.005 0.01 0.015 0.02 0.03 0.04];
%phi=0.1;
NG = 40;
%rho = 1/sigmanoise;

for snri = 1 : length(phivec)
    rho = 10^((snrvec(1)-30)/10)/sigmanoise;
    phi = phivec(snri);
    nu = sqrt(log(2)/phi-height^2);
    sum1 = 0;sum2=0;sum3=0;
    parfor cti = 1 : ct
        loc = zeros(M,2);            
        loc(1,1) = D_leng/2*rand(1,1)-D_leng/2; %user 1 is in the left plane
        loc(2,1) = D_leng/2*rand(1,1); %user 1 is in the left plane
        loc(:,2) = 0;%D*rand(M,1)-D/2; %width,  
        x1 = loc(1,1); x2 = loc(2,1); 
        y1 = loc(1,2); y2 = loc(2,2);   
       
        pin1 = x1;%pin1vec(row);
        pin2 = x2;%pin2vec(col); %these are the optimal locations
        
        %need to regenerate the distances
        d11 = (x1-pin1)^2+y1^2+height^2;%for DL, pin 1 to U1
        d12 = (x1-pin2)^2+y1^2+height^2;% pin2 to u1
        d21 = (x2-pin1)^2+y2^2+height^2;%pin 1 to U2
        d22 = (x2-pin2)^2+y2^2+height^2;%pin 2 to U2

        R1 =  exp(-phi*d12) * log2(1+eta/d11/(eta/d12+1/rho))...
            +  (1-exp(-phi*d12)) * log2(1+rho*eta/d11);
        R2 =  exp(-phi*d21) * log2(1+eta/d22/(eta/d21+1/rho))...
            + (1-exp(-phi*d21)) * log2(1+rho*eta/d22); 
        sum_bamai(cti) = R1+R2; %the sum rate of the new multiple access-optimized
        sum_app(cti) = (1-exp(-phi*d12)) * log2(1+rho*eta/d11)+...
            (1-exp(-phi*d21)) * log2(1+rho*eta/d22);

        %for TDMA, we use the users' x-coordinations for pinching antennas
        sum_omai(cti) = (log2(1+rho*eta/d11) + log2(1+rho*eta/d22))/2;
 
        if sum_bamai(cti) >= sum_omai(cti) 
            sum1 = sum1 + 1;
        end 
 
        if sum_app(cti) >= sum_omai(cti) 
            sum2 = sum2 + 1;
        end 

        %test
        if x2-x1 >= nu 
            sum3 = sum3 + 1;
        end 
    end  
    prob_gain(snri) = sum1/ct; 
    prob_gainapp(snri) = sum2/ct; 
    testx(snri) = sum3/ct;

    %analytical results
    nu = sqrt(log(2)/phi-height^2);
    if nu >= D_leng
        prob_gain_ana(snri) = 0;
    elseif nu<= D_leng/2 
        prob_gain_ana(snri) = 2*(D_leng^2/4-nu^2)/D_leng^2+1/2;
    else
        prob_gain_ana(snri) = 2*(D_leng-nu)^2/D_leng^2;
    end
 
end

%figure
plot( phivec, prob_gain,phivec, prob_gainapp, phivec,prob_gain_ana) 
%plot(snrvec, sum_oma,snrvec, sum_bama,snrvec, sum_diff, snrvec,sum_highsnr, snrvec,sum_diffana) 

%plot(snrvec, sum_diff,snrvec, sum_oma,snrvec, sum_bama,snrvec,sum_diffana) 
title(['phi =' num2str(phi), 'Dleng =' num2str(D_leng)]);
 
[prob_gainapp;prob_gain_ana]