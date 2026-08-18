clc; clear;close all;
% format short
reps=1; %重复次数
dim=160;  %维度
global initial_flag;
for index =10  % F1:Ellipsoid  F2:Rosenbrock  F3:Ackley  F4:Griewank  F5:Rastrigin  F6:CEC05 F10  F7:CEC05 F16  F8:CEC05 F19 F9:@Weierstrass
    initial_flag=0;
%     disp(['正在测试的函数序号为：',num2str(index)])
    fun = benchmark(index,dim);       %测试函数
    if dim < 30
        NFEmax=11*dim;
    else
        NFEmax=1000;
    end
    [database,convergence]=SALGPO_Wu(fun,reps,NFEmax,index);
%     database(index)=TL_SSLPSO(fun,reps,NFEmax,index);
%     Database(1,index)={database};
%     zzz=[2*dim:1:length(Database{1, index}.num(1,:))];
% %     zzz(zzz==0) = 1;
% figure(index)
%     test=Database{1, index}.num(1,:)  ;
%     plot(zzz,test(zzz),'-g','LineWidth',1.5);
%     hold on
%         test=Database{1, index}.num(2,:)  ;
%     plot(zzz,test(zzz),'-b','LineWidth',1.5);
%     hold on
%         test=Database{1, index}.num(3,:)  ;
%     plot(zzz,test(zzz),'-r','LineWidth',1.5);
%     hold on
    
end
