clc; clear;close all;

for dim_index=1
    n=[10;20;30];
    dim=n(dim_index);
    % dim=10;  %维度
    reps=30; %重复次数
    global initial_flag;
    for index =1  % F1:Ellipsoid  F2:Rosenbrock  F3:Ackley  F4:Griewank  F5:Rastrigin  F6:CEC05 F10  F7:CEC05 F16  F8:CEC05 F19 F9:@Weierstrass
        initial_flag=0;
        %     disp(['正在测试的函数序号为：',num2str(index)])
        fun = benchmark(index,dim);       %测试函数
        if dim <= 30
            NFEmax=11*dim;
        else
            NFEmax=1000;
        end

        [database1,convergence1]=SAMSO(fun,reps,NFEmax,index);
        [database2,convergence2]=SAHO(fun,reps,NFEmax,index);
        [database3,convergence3]=FSAPSO(fun,reps,NFEmax,index);
        [database4,convergence4]=SALGPO(fun,reps,NFEmax,index);
        %     [database5,convergence5]=SALGPO_Kriging(fun,reps,NFEmax,index);
        EA1_Database(1,index)={database1};
        EA2_Database(1,index)={database2};
        EA3_Database(1,index)={database3};
        EA4_Database(1,index)={database4};
        %     Database5(1,index)={database5};
        %% Plot figure
        if dim<=30
            zzz=[0:11:NFEmax];
        else
            zzz=[100:20:NFEmax];
        end
        zzz(zzz==0) = 1;
        figure(index)
        if index==6
            test=convergence1{1,index};
            plot(zzz,test(zzz),'-^g');
            hold on
            test=convergence2{1,index};
            plot(zzz,test(zzz),'-*b');
            hold on
            test=convergence3{1,index};
            plot(zzz,test(zzz),'-^k');
            hold on
            test=convergence4{1,index};
            plot(zzz,test(zzz),'-*r');
            hold on
            %         test=convergence5{1,index};
            %         plot(zzz,test(zzz),'-om');
            %         hold on

            legend('SAMSO','SAHO','FSAPSO','SALGPO')
            xlabel( 'Number of function evaluations' )
            ylabel( 'Average current best' )

            s1=num2str(dim);
            s2='D';
            s3='_';
            s4 = 'fun';
            s5 = num2str(index);
            s6='_run';
            s7=num2str(reps);
            filename = strcat(s1,s2,s3,s4,s5,s6,s7);
            saveas(gca,filename,'fig');         %保存多个图片
        else
            test=log10(convergence1{1,index});
            plot(zzz,test(zzz),'-^g');
            hold on
            test=log10(convergence2{1,index});
            plot(zzz,test(zzz),'-*b');
            hold on
            test=log10(convergence3{1,index});
            plot(zzz,test(zzz),'-^k');
            hold on
            test=log10(convergence4{1,index});
            plot(zzz,test(zzz),'-*r');
            hold on
            %         test=log10(convergence5{1,index});
            %         plot(zzz,test(zzz),'-om');
            %         hold on

            legend('SAMSO','SAHO','FSAPSO','SALGPO')
            xlabel( 'Number of function evaluations' )
            ylabel( 'Average current best (log)' )

            s1=num2str(dim);
            s2='D';
            s3='_';
            s4 = 'fun';
            s5 = num2str(index);
            s6='_run';
            s7=num2str(reps);
            filename = strcat(s1,s2,s3,s4,s5,s6,s7);
            saveas(gca,filename,'fig');         %保存多个图片
        end
    end
    randomData = {EA1_Database,EA2_Database,EA3_Database,EA4_Database};
    save(filename,'randomData')

    clear;
end