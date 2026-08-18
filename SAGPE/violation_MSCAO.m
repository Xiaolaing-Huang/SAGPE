function [m, g]=violation_MSCAO(x,func_num)
format   rat
if func_num==1 m=violation1(x);
elseif func_num==2 m=violation2(x);
elseif func_num==3 
    [m, g]=violation3(x);
elseif func_num==4 m=violation4(x);
elseif func_num==5 m=violation5(x);
elseif func_num==6 m=violation6(x);
elseif func_num==7 m=violation7(x);
elseif func_num==8 m=violation8(x);
elseif func_num==9 m=violation9(x);
elseif func_num==10 m=violation10(x);
elseif func_num==11 m=violation11(x);
elseif func_num==12 m=violation12(x);
end
    
% 1.Three-bar truss design problem 三条桁架设计问题
function m=violation1(x)
g1=2*(sqrt(2)*x(:,1)+x(:,2))./(sqrt(2)*(x(:,1).^2)+2*x(:,1).*x(:,2))-2;
g2=2*x(:,2)./(sqrt(2)*(x(:,1).^2)+2*x(:,1).*x(:,2))-2;
g3=2./(sqrt(2)*x(:,2)+x(:,1))-2;
g=[g1,g2,g3];
m=wy(g);

% 2.Pressure vessel design 压力容器设计
function m=violation2(x)
g1=-x(:,1)+0.0193*x(:,3);
g2=-x(:,2)+0.00954*x(:,3);
g3=(-pi)*(x(:,3).^2).*x(:,4)-(4/3)*pi*(x(:,3).^3)+1296000;
g4=x(:,4)-240;
g=[g1,g2,g3,g4];
m=wy(g);

% 3.Tension/compression spring design 拉伸/压缩弹簧的设计
function [m, g]=violation3(x)
g1=-((x(:,2).^3).*x(:,3))./(71785*(x(:,1).^4))+1;
g2=(4*(x(:,2).^2)-x(:,1).*x(:,2))./(12566*(x(:,2).*(x(:,1).^3)-(x(:,1).^4)))+1./(5108*(x(:,1).^2))-1;
g3=-(140.45*x(:,1))./((x(:,2).^2).*x(:,3))+1;
g4=(x(:,1)+x(:,2))./1.5-1;
g=[g1,g2,g3,g4];
m=wy(g);

% 4.Welded beam design 焊接梁设计
function m=violation4(x)
to=6000./(sqrt(2)*x(:,1).*x(:,2));
R=(sqrt(x(:,2).^2+x(:,1).^2+x(:,3).^2+2*x(:,1).*x(:,3)))/2;
J=2*sqrt(2)*x(:,1).*x(:,2).*((x(:,2).^2)/12+((x(:,1)+x(:,3)).^2)/4);
tp=(6000*(14+0.5*x(:,2)).*R)./J;
t=sqrt(to.^2+to.*tp.*(x(:,2)./R)+tp.^2);
g1=t-13600;
g2=(6*6000*14)./(x(:,4).*(x(:,3).^2))-30000;
g3=x(:,1)-x(:,4);
g4=0.10471*(x(:,1).^2)+0.04811*x(:,3).*x(:,4).*(14+x(:,2))-5;
g5=0.125-x(:,1);
g6=(4*6000*(14^3))./(30*(10^6)*(x(:,3).^3).*x(:,4))-0.25;
g7=6000-((20.065*(10^6)*x(:,3).*(x(:,4).^3))/196).*(1-(x(:,3)/28)*sqrt(5/8));
g=[g1,g2,g3,g4,g5,g6,g7];
m=wy(g);

% 5.Speed reducer design problem 减速器的设计问题
function m=violation5(x)
g1=27./(x(:,1).*(x(:,2).^2).*x(:,3))-1;
g2=397.5./(x(:,1).*(x(:,2).^2).*(x(:,3).^2))-1;
g3=(1.93*(x(:,4).^3))./(x(:,2).*(x(:,6).^4).*x(:,3))-1;
g4=(1.93*(x(:,5).^3))./(x(:,2).*(x(:,7).^4).*x(:,3))-1;
g5=(sqrt((745*x(:,4)./(x(:,2).*x(:,3))).^2+16.9*(10^6)))./(110*(x(:,6).^3))-1;
g6=(sqrt((745*x(:,5)./(x(:,2).*x(:,3))).^2+157.5*(10^6)))./(85*(x(:,7).^3))-1;
g7=(x(:,2).*x(:,3))./40-1;
g8=(5*x(:,2))./x(:,1)-1;
g9=x(:,1)./(12*x(:,2))-1;
g10=(1.5*x(:,6)+1.9)./x(:,4)-1;
g11=(1.1*x(:,7)+1.9)./x(:,5)-1;
g=[g1,g2,g3,g4,g5,g6,g7,g8,g9,g10,g11];
m=wy(g);

% 6.Gear train problem 齿轮组的设计问题
function m=violation6(x)
N=size(x,1);
m=zeros(N,1);

% 7.Belleville spring design problem 蝶形弹簧设计问题
function m=violation7(x)
N=size(x,1);
E=30*10^6;   %30e6;
K=x(:,4)./x(:,3);  % K必须要大于0 
a=6*((K-1)./K).^2./(pi*log(K));
b=6*(((K-1)./log(K))-1)./(pi*log(K));
c=6*((K-1)/2)./(pi*log(K));
%g1=200-4*0.2*E*(b.*(x(:,1)-0.1)+c.*x(:,2))./((1-0.3^2)*a.*x(:,4).^2);
%g2=4*0.2*E*((x(:,1)-0.1).*(x(:,1)-0.2).*x(:,2)+x(:,2).^3)./((1-0.3^2)*a.*x(:,4).^2)-5400;
d=x(:,1)./x(:,2);
fa=zeros(N,1);
for i=1:N
    if d(i)<=1.4 
        fa(i)=1;
    elseif d(i)<2.8 
        fa(i)=12.04*exp(-2.342*d(i))+0.488;
    else
        fa(i)=0.5;
    end
end
g3=fa.*d-0.2;
g4=2-x(:,1)-x(:,2);
g5=12.01-x(:,4);
g6=x(:,4) -x(:,3);
g7=0.3-x(:,1)./(x(:,4)-x(:,3));
g=[-g3,-g4,-g5,-g6,-g7];
m=wy(g);

%8.Cantilever beam design
function m=violation8(x)
g=61./(x(:,1).^3)+37./(x(:,2).^3)+19./(x(:,3).^3)+7./(x(:,4).^3)+1./(x(:,5).^3)-1;
m=wy(g);

%9.I-beam design
function m=violation9(x)
g=2*x(:,1).*x(:,3)+x(:,3).*(x(:,2)-2*x(:,4));
m=wy(g);

%10.heat exchanger design
function m=violation10(x)
g1=0.0025*(x(:,4)+x(:,6))-1;
g2=0.0025*(x(:,5)+x(:,7)-x(:,4))-1;
g3=0.01*(x(:,8)-x(:,5))-1;
g4=833.33252*x(:,4)+100*x(:,1)-x(:,1).*x(:,6)-83333.333;
g5=1250*x(:,5)+x(:,2).*x(:,4)-x(:,2).*x(:,7)-1250*x(:,4);
g6=x(:,3).*x(:,5)-2500*x(:,5)-x(:,3).*x(:,8)+1250000;
g=[g1,g2,g3,g4,g5,g6];
m=wy(g);

%11.Corrugated bulkhead design
function m=violation11(x)
g1=8.94*(x(:,1)+sqrt(x(:,3).^2-x(:,2).^2))-x(:,4).*x(:,2).*(0.4*x(:,1)+(1/6)*x(:,3));
g2=2.2*(8.94*(x(:,1)+sqrt(x(:,3).^2-x(:,2).^2))).^(4/3)-x(:,4).*(x(:,2).^2).*(0.2*x(:,1)+(1/12)*x(:,3));
g3=0.0156*x(:,1)+0.15-x(:,4);
g4=0.0156*x(:,3)+0.15-x(:,4);
g5=1.05-x(:,4);
g6=x(:,2)-x(:,3);
g=[g1,g2,g3,g4,g5,g6];
m=wy(g);

% 12.Tubular Column Design
function m=violation12(x)
g1=5./((pi).*x(:,1).*x(:,2))-1;
g2=1250./((pi).^3*0.85.*x(:,1).*x(:,2).*(x(:,1).^2+x(:,2).^2))-1;
g=[g1,g2];
m=wy(g);

function sum=wy(m)
[a,b]=size(m);   %a为种群个数，b为约束函数个数
C=1E-6;
%C=0;
sum=zeros(a,1);
for i=1:a %从1到N个个体
    for j=1:b
        if m(i,j)>0  %如果违反g1
            sum1=m(i,j);  
            %如果违反值sum1>0，可视为满足g1
            if sum1<C
                sum1=0;
            end
        else
            sum1=0;
        end
        sum(i)=sum(i)+sum1; %违反约束值之和
    end
end




