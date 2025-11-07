clear
close all

ct = 5000;
snr=1;
Mvec=[1:5];
D = 10;
height =  3; %d 
snrvec = [0:5 : 30];
sigmanoise = 10^(-12);
M=3;
f = 28e9; % 28 GHz
c = 3e8; % speed of light
lambda = c/f; % free space wavelength 
eta = (c/4/pi/f)^2;
D_leng =1*D; 
phi=0.02;
NG = 40;
%rho = 1/sigmanoise;
for snri = length(snrvec) 
    rho = 10^((snrvec(snri)-30)/10)/sigmanoise;
    sum1=0;sum2=0;sum3=0;
    for cti = 1  
        loc = zeros(M,2);            
        loc(1,1) = D_leng/M*rand(1,1)-3*D_leng/M/2; %user 1 is in the left plane
        loc(3,1) = D_leng/M*rand(1,1)+D_leng/M/2;
        % loc(1,1) = D_leng/M*rand(1,1)/4-3*D_leng/M/4;%D_leng/M*rand(1,1)-3*D_leng/M/2; %user 1 is in the left plane
        % loc(3,1) = D_leng/M*rand(1,1)/4+D_leng/M/2;%D_leng/M*rand(1,1)+D_leng/M/2;
        loc(2,1) = D_leng/M*rand(1,1)-D_leng/M/2; %user 1 is in the left plane
        loc(:,2) = 0;%D*rand(M,1)-D/2; %width,  
        x1 = loc(1,1); x2 = loc(2,1); x3 = loc(3,1); 
        y1 = loc(1,2); y2 = loc(2,2); y3 = loc(3,2);

        
        pin1 = x1;%pin1vec(row);
        %pin2 = x2;%pin2vec(col); %these are the optimal locations
        pin3 = x3;%pin2vec(col); %these are the optimal locations
        
        steppin = D_leng/M/2/200;
        pinvec = [x1 : steppin : x3];%[-D_leng/M/2 : steppin : D_leng/M/2];
        for ip = 1 : length(pinvec)
            pin2 = pinvec(ip);
            %need to regenerate the distances
            d12 = (x1-pin2)^2+y1^2+height^2; %U1 to Pin 2
            d22 = (x2-pin2)^2+y2^2+height^2; %U2 to Pin 2
            d32 = (x3-pin2)^2+y3^2+height^2; %U3 to Pin 3
            
            R2_all(ip) =  exp(-phi*d12) * exp(-phi*d32) * ...
                log2(1+eta/d22/(eta/d12+eta/d32+1/rho))...
                + exp(-phi*d12)* (1-exp(-phi*d32)) * log2(1+eta/d22/(eta/d12+1/rho))...
                + exp(-phi*d32)* (1-exp(-phi*d12)) * log2(1+eta/d22/(eta/d32+1/rho))...
                + (1-exp(-phi*d12)) * (1-exp(-phi*d32)) * log2(1+rho*eta/d22); 
            Rlog(ip) = log2(R2_all(ip));
            R2_snr(ip) = (1-exp(-phi*d12)) * (1-exp(-phi*d32)) * log2(1+rho*eta/d22);
            R2_snrx(ip) = (1-exp(-phi*d12)) * (1-exp(-phi*d32)) *  ( rho*eta/d22);
            Rlogsnr(ip) = log2(R2_snr(ip));
            part1(ip) = (1-exp(-phi*d12))    ;
            part3(ip) =  log2(1+rho*eta/d22); 
            part2(ip) =  (1-exp(-phi*d32))  ; 
        end
    end

end

plot(pinvec,R2_snr, (pinvec),  (part1),pinvec, (part2),pinvec, (part2.*part1), pinvec, part3)
%plot(  (pinvec),   (part1x),pinvec,  (part1y),pinvec,  (part1))
% figure 
% plot(pinvec,R2_snrx)
pinvec = [x1: steppin : x3];
c1 = y1^2+height^2;
temp1 = (pinvec-x1).^2+c1;
c2 = y2^2+height^2;
temp2 = (pinvec-x2).^2+c2;
f22 = 2*phi*(pinvec-x1).*exp(-phi*temp1)./(1-exp(-phi*temp1));
f3 = log2(1+rho*eta./temp2);
ftt = -1/log(2)*2*rho*eta*(pinvec-x2)./...
    (temp2.^2+rho*eta*temp2)./f3;
c3 = y3^2+height^2;
temp3 = (x3-pinvec).^2+c3;
f11 = -2*phi*(x3-pinvec).*exp(-phi*temp3)./(1-exp(-phi*temp3));
ffapp = -1/log2(rho*eta)/log(2)*2*(pinvec-x2)./((pinvec-x2).^2+height^2);

fori = (1-exp(-phi*temp1)).*(1-exp(-phi*temp3));
delta = (x3-x1)/2;
%w = [-delta/2:delta/100:delta/2];
 
%plot(pinvec, f11+f22,pinvec, ffapp, pinvec, f11+f22+ffapp)
plot(pinvec, R2_all,pinvec, R2_snr)
% f1 = (1-exp(-phi*temp1));
% f2 = (1-exp(-phi*temp3));
% f3 = f1.*f2;
% plot(pinvec, f1, pinvec, f2, pinvec, f3)

% plot(pinvec, f11,pinvec, f22,pinvec, ftt, pinvec, f11+f22+ftt)
% plot( pinvec, f11+f22+ftt, pinvec, f11+f22+ffapp)
% figure
% plot( pinvec,  ffapp)
%plot( pinvec, ftt)

%%%%%%%%% middle
    pin1 = x1;%pin1vec(row);
    pin3 = x3;
    pin2 = (x1+x3)/2;
    d12 = (x1-pin2)^2+y1^2+height^2; %U1 to Pin 2
    d22 = (x2-pin2)^2+y2^2+height^2; %U2 to Pin 2
    d32 = (x3-pin2)^2+y3^2+height^2; %U3 to Pin 3
    
    R_middle =  exp(-phi*d12) * exp(-phi*d32) * ...
        log2(1+eta/d22/(eta/d12+eta/d32+1/rho))...
        + exp(-phi*d12)* (1-exp(-phi*d32)) * log2(1+eta/d22/(eta/d12+1/rho))...
        + exp(-phi*d32)* (1-exp(-phi*d12)) * log2(1+eta/d22/(eta/d32+1/rho))...
        + (1-exp(-phi*d12)) * (1-exp(-phi*d32)) * log2(1+rho*eta/d22);

%%%%%%%%%%%%%%%%

[z1,z2] = max(R2_all );
[z3,z4] = max(R2_snr);
[z5,z6] = max(R2_snrx);
[z7,z8] = min(abs(pinvec-x2));
[rate_cal(pinvec,loc, z2, height, phi, rho,eta) ...
    rate_cal(pinvec,loc, z4, height, phi, rho,eta) ...
    rate_cal(pinvec,loc, z6, height, phi, rho,eta)...
    rate_cal(pinvec,loc, z8, height, phi, rho,eta) R_middle]

[loc(:,1)' pinvec(z2)]
function output = rate_cal(pinvec,loc, ind, height, phi, rho,eta )
    x1 = loc(1,1); x2 = loc(2,1); x3 = loc(3,1); 
    y1 = loc(1,2); y2 = loc(2,2); y3 = loc(3,2);
    pin1 = x1;%pin1vec(row);
    pin3 = x3;
    pin2 = pinvec(ind);
    d12 = (x1-pin2)^2+y1^2+height^2; %U1 to Pin 2
    d22 = (x2-pin2)^2+y2^2+height^2; %U2 to Pin 2
    d32 = (x3-pin2)^2+y3^2+height^2; %U3 to Pin 3
    
    output =  exp(-phi*d12) * exp(-phi*d32) * ...
        log2(1+eta/d22/(eta/d12+eta/d32+1/rho))...
        + exp(-phi*d12)* (1-exp(-phi*d32)) * log2(1+eta/d22/(eta/d12+1/rho))...
        + exp(-phi*d32)* (1-exp(-phi*d12)) * log2(1+eta/d22/(eta/d32+1/rho))...
        + (1-exp(-phi*d12)) * (1-exp(-phi*d32)) * log2(1+rho*eta/d22); 
end


 
 