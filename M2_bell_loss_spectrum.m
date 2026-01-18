%利用贝尔朗伯特公式计算吸收率
%计算I(x)=I0exp(-αx)
clc
close all
clear all


% 环境参数定义
n0 = 1;
n1 = 1.45 - 3i;
n2 = 3.45 - 2i;

Z0 = 377;

d1 = 200e-9;

% 定义物镜参数
NA = 0.5;
theta_max = asin(NA);
d = 1; %工作距离
rho = d * tan(theta_max);%物镜的半径

%可变参数
N = 20;%物镜光阑分成N个同心圆环
theta_start=0;%积分角度
dtheta = 1.5*pi/180;%积分角度的步长
theta_end = theta_max;%积分角度的终值

%菲涅尔公式计算
m=1;
lambda_start = 500e-9;
dlambda = 1e-9;
lambda_end = 2000e-9;

for lambda = lambda_start:dlambda:lambda_end

    alpha1 = 4*pi/lambda*abs(imag(n1));

    Ir = 0;
    Ir_tot = 0;
    It = 0;
    Ii_tot = 0;
    A = 0;

    for theta = 30/180*pi 

        theta0 = theta;
        %以n0 n1 n2
        %     d1
        %计算得到所有界面的反射率和透射率
        sin0 = sin(theta0);
        sin1 = (n0/n1)*sin0;
        sin2 = (n0/n2)*sin0;

        cos0 = cos(theta0);
        cos1 = sqrt(1 - sin1.^2);
        cos2 = sqrt(1 - sin2.^2);
        % 采用+iwt定义，exp(-i*n1*kx*x-i*n1*kz*z+iwt)
        % -(n'-in")(θ'+iθ")
        % 如果real(cos1) <0 则-n'θ'>0,电场变大
        % 但是？乘积的实部应该是n'θ'+n"θ"，万一θ"小于零呢？？？？？？？？

        if real(cos1)<0
            cos1 = -cos1; 
        end

        if real(cos2)<0
            cos2 = -cos2;
        end

        k0  = 2*pi/lambda;
        kx  = k0*n0*sin(theta0);
        kz1 = sqrt((k0*n1)^2 - kx^2);
        %eta = exp(-imag(kz1)*d1);  % 这是“单程穿过膜厚”的强度衰减

        %首先计算s光
        r01 = (n1*cos1 - n0*cos0) / (n1*cos1 + n0*cos0);
        t01 = 2*n0*cos0 / (n1*cos1 + n0*cos0);
        r10 = (n0*cos0 - n1*cos1) / (n1*cos1 + n0*cos0);        
        r12 = (n2*cos2 - n1*cos1) / (n2*cos2 + n1*cos1);
        t12 = 2*n1*cos1 / (n2*cos2 + n1*cos1);

        %计算n0 n1 n2产生的r012和t012
        %[r012, t012] = r_and_t_3layers(r01,t01,r12,t12,d1,n1,lambda,theta1);
        delta = 2*pi/lambda*n1*d1*cos1;%单倍光程差
        r012 = (r01+r12*exp(-1i*2*delta))/(1-r10*r12*exp(-1i*2*delta));
        t012 = t01*t12*exp(-1i*delta)/(1-r10*r12*exp(-1i*2*delta));

        Rs012 = abs(r012)^2;
        Ts012 = real(n2*cos2)/real(n0*cos0) * abs(t012)^2;
        AS = 1-Rs012-Ts012;

        l = d1/cos1;
        part1 = real(n1*cos1) / real(n0*cos0);
        
        part2 = abs(t01)^2*(1-exp(-alpha1*l))*(1+exp(-alpha1*l)*abs(r12)^2);

        part3 = 1/(1-(exp(-alpha1*l))^2*abs(r12)^2*abs(r10)^2);

        AS = part1 * part2 * part3;
        AS1(m) = abs(part1 * part2 * part3);

        %%问题，p光，反射透射得到的吸收率和直接计算的吸收率不相等
        
        
        % 计算p光
        r01 = (n1*cos0 - n0*cos1) / (n1*cos0 + n0*cos1);
        t01 = 2*n0*cos0 / (n1*cos0 + n0*cos1);
        r10 = (n0*cos1 - n1*cos0) / (n0*cos1 + n1*cos0);

        r12 = (n2*cos1 - n1*cos2) / (n2*cos1 + n1*cos2);
        t12 = 2*n1*cos1 / (n2*cos1 + n1*cos2);

        % 计算n0 n1 n2产生的r012和t012
        % [r012, t012] = r_and_t_3layers(r01,t01,r12,t12,d1,n1,lambda,theta1);
        delta = 2*pi/lambda*n1*d1*cos1;%单倍光程差
        r012 = (r01+r12*exp(-1i*2*delta))/(1-r10*r12*exp(-1i*2*delta));
        t012 = t01*t12*exp(-1i*delta)/(1-r10*r12*exp(-1i*2*delta));

        Rs012 = abs(r012)^2;
        Ts012 = real(n2*cos2)/real(n0*cos0) * abs(t012)^2;
        AS = 1-Rs012-Ts012;

        l = d1/cos1;
        part1 = real(n1*cos1) / real(n0*cos0);
        
        part2 = abs(t01)^2*(1-exp(-alpha1*l))*(1+exp(-alpha1*l)*abs(r12)^2);

        part3 = 1/(1-(exp(-alpha1*l))^2*abs(r12)^2*abs(r10)^2);

        AP = part1 * part2 * part3;
        AP1(m) = abs(part1 * part2 * part3);
        
        %单个theta角下吸收的总能量
        %A = A + (AS+AP)/2*(tan(theta+dtheta)^2 - tan(theta)^2);
        %总入射功率
        %Ii_tot = Ii_tot + real(n0*cos(theta0))*(tan(theta+dtheta)^2 - tan(theta)^2);

    end

    %Atot(m)=A/Ii_tot;
    m = m+1;

end

lambda = lambda_start:dlambda:lambda_end;
plot(lambda,AS1,lambda,AP1)

%s光反射系数,透射系数计算
%已经验证，计算没有问题

function [rs, ts, Rs, Ts] = s_light(n0, n1, theta0)
    theta1 = asin(n0*sin(theta0)/n1);

    rs = (n1*cos(theta1) - n0*cos(theta0)) / (n1*cos(theta1) + n0*cos(theta0));
    ts = 2*n0*cos(theta0) / (n1*cos(theta1) + n0*cos(theta0));
    Rs = rs^2;
    Ts = (n1*cos(theta1))/(n0*cos(theta0)) * ts^2;

end

%p光反射系数,透射系数计算
%已经验证，计算没有问题

function [rp, tp, Rp, Tp] = p_light(n0, n1, theta0)
    theta1 = asin(n0*sin(theta0)/n1);

    rp = (n1*cos(theta0) - n0*cos(theta1)) / (n1*cos(theta0) + n0*cos(theta1));
    tp = 2*n0*cos(theta0) / (n1*cos(theta0) + n0*cos(theta1));
    Rp = rp^2;
    Tp = (n1*cos(theta1))/(n0*cos(theta0)) * tp^2;

end

%计算下三层膜的反射系数和透射系数
%计算基础，下三层膜的反射系数和透射系数
%计算基础，上面两层介质膜的反射系数和透射系数
function [r, t] = r_and_t_3layers(r01,t01,r12,t12,d,n,lambda,theta)

    delta = 2*pi/lambda*n*d*cos(theta);%单倍光程差
    r = (r01+r12*exp(-i*2*delta))/(1+r01*r12*exp(-i*2*delta));
    t = t01*t12*exp(-i*delta)/(1+r01*r12*exp(-i*2*delta));

end