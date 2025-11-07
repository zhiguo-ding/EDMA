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
phi=0.02;
NG = 40;
%rho = 1/sigmanoise;
for snri = 1 : length(snrvec)
    rho = 10^((snrvec(snri)-30)/10)/sigmanoise;
    sum1 = 0;
    parfor cti = 1 : ct
        loc = zeros(M,2);            
        loc(1,1) = D_leng/2*rand(1,1)-D_leng/2; %user 1 is in the left plane
        loc(2,1) = D_leng/2*rand(1,1); %user 1 is in the left plane
        loc(:,2) = D*rand(M,1)-D/2; %width,  
        x1 = loc(1,1); x2 = loc(2,1);  
        y1 = loc(1,2); y2 = loc(2,2);    
        
       
        pin1 = x1;%pin1vec(row);
        pin2 = x2;%pin2vec(col); %these are the optimal locations
        
        %need to regenerate the distances
        d11 = (x1-pin1)^2+y1^2+height^2;%UL- U1 to Pin 1
        d12 = (x2-pin1)^2+y2^2+height^2;%U2 to Pin 1
        d21 = (x1-pin2)^2+y1^2+height^2;%U1 to Pin 2
        d22 = (x2-pin2)^2+y2^2+height^2;%U2 to Pin 2

        R1 =  exp(-phi*d12) * log2(1+eta/d11/(eta/d12+1/rho))...
            +  (1-exp(-phi*d12)) * log2(1+rho*eta/d11);
        R2 =  exp(-phi*d21) * log2(1+eta/d22/(eta/d21+1/rho))...
            + (1-exp(-phi*d21)) * log2(1+rho*eta/d22); 
        sum_bamai(cti) = R1+R2; %the sum rate of the new multiple access-optimized
        

        %for TDMA 
        sum_omai(cti) = (log2(1+rho*eta/d11) + log2(1+rho*eta/d22))/2;
 
        sum_diffi(cti) = sum_bamai(cti) - sum_omai(cti);
        % sum_highsnri(cti) = (1-exp(-phi*d12)) * log2(1+rho*eta/d11)+...
        %      (1-exp(-phi*d21)) * log2(1+rho*eta/d22) - sum_omai(cti);
        sum_highsnri(cti) = (1/2-exp(-phi* ( (x2-x1)^2+y2^2+height^2 ) ))...
            * log2(1+rho*eta/(y1^2+height^2))+...
             (1/2-exp(-phi*((x2-x1)^2+y1^2+height^2))) ...
             * log2(1+rho*eta/d22);% - sum_omai(cti);

    end  
    sum_diff(snri) =  mean(sum_diffi); 
    sum_highsnr(snri) =  mean(sum_highsnri); 
    sum_oma(snri) =  mean(sum_omai); 
    sum_bama(snri) =  mean(sum_bamai); 
    
    

    %analytical results
    T1 = 2*sqrt(pi)/D_leng/sqrt(phi)*...
        (erf(sqrt(phi)*D_leng)-erf(sqrt(phi)*D_leng/2))...
        +2/phi/D_leng^2*(1-2*exp(-phi*D_leng^2/4)+exp(-phi*D_leng^2));       

    a=height^2; b=eta*rho;
    tau2 = D/2*log2(D^2/4+a+b);
    term1 = tau2 - log2(exp(1))*D + 2*log2(exp(1))*sqrt(a+b)*atan(D/2/sqrt(a+b));
    a=height^2; b=0;
    tau2 = D/2*log2(D^2/4+a+b);
    term2 = tau2 - log2(exp(1))*D + 2*log2(exp(1))*sqrt(a+b)*atan(D/2/sqrt(a+b));
    logave = 2/D*(term1-term2);

    sum_diffana(snri) = 2*(1/2-exp(-phi*height^2)*T1*sqrt(pi)/D/sqrt(phi)*erf(sqrt(phi)*D/2))...
        *logave;  
end

%figure
plot( snrvec, sum_diff, snrvec,sum_highsnr, snrvec,sum_diffana) 
%plot(  snrvec,sum_highsnr, snrvec,sum_diffana) 

%plot(snrvec, sum_oma,snrvec, sum_bama ) 
%plot(snrvec, sum_oma,snrvec, sum_bama,snrvec, sum_diff, snrvec,sum_highsnr, snrvec,sum_diffana) 
%plot(snrvec, sum_diff,snrvec, sum_oma,snrvec, sum_bama,snrvec,sum_diffana) 
%title(['phi =' num2str(phi), 'Dleng =' num2str(D_leng)]);
 
 