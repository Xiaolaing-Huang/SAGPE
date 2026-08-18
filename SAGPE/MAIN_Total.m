clc; clear;close all;

for dim_index=3 : 5
    n=[10;20;30;50;100;2];
    dim=n(dim_index);
    % dim=10;  %维度
    reps = 30;
    global initial_flag;
    for index =1 : 8  % F1:Ellipsoid  F2:Rosenbrock  F3:Ackley  F4:Griewank  F5:Rastrigin  F6:CEC05 F10  F7:CEC05 F16  F8:CEC05 F19 F9:@Weierstrass
        initial_flag=0;
        %     disp(['正在测试的函数序号为：',num2str(index)])
        fun = benchmark(index,dim);       %测试函数
        % fun = CEC2005_benchmark(index,dim);
        if dim < 30
            NFEmax=11*dim;
        else
            NFEmax=1000;
        end

        % [database1,convergence1]=SA_NeGPE(fun,reps,NFEmax,index);
        % [database1,convergence1]=SAMSO(fun,reps,NFEmax,index);
        % [database2,convergence2]=SAHO(fun,reps,NFEmax,index);
        % [database3,convergence3]=FSAPSO(fun,reps,NFEmax,index);
        % [database4,convergence4]=TL_SSLPSO(dim,reps,NFEmax,index);
        [database5,convergence5]=SALGPO(fun,reps,NFEmax,index);
        [database6,convergence6]=SALGPO_RBF(fun,reps,NFEmax,index);   %这是正确的SA-NeGPE
        %         [database5,convergence5]=SHPSO(fun,reps,NFEmax,index);
        % [database5,convergence5]=SALGPO_Wu(fun,reps,NFEmax,index);
        % [database7,convergence7]=LSADE_dynamic(fun,reps,NFEmax,index);
        % [database8,convergence8]=AutoSAEA(fun,reps,NFEmax,index);
        % [database9,convergence9]=IDRCEA(fun,reps,NFEmax,index);
        % [database6,convergence6]=DE_duizhao(fun,reps,NFEmax,index);   %这是正确的SA-NeGPE


        EA1_Database(1,index)={database1};
        EA2_Database(1,index)={database2};
        EA3_Database(1,index)={database3};
        % EA4_Database(1,index)={database4};
        % EA5_Database(1,index)={database5};
        % EA6_Database(1,index)={database6};
        % EA7_Database(1,index)={database7};
        % EA8_Database(1,index)={database8};
        % EA9_Database(1,index)={database9};

        % data_mean1(1,index) = database1.Best_mean;
        % data_mean2(1,index) = database2.Best_mean;
        % data_mean3(1,index) = database3.Best_mean;
        % data_mean4(1,index) = database4.Best_mean;
        % data_mean5(1,index) = database5.Best_mean;
        % data_mean6(1,index) = database6.Best_mean;

        % data_std1(1,index) = database1.Best_std;
        % data_std2(1,index) = database2.Best_std;
        % data_std3(1,index) = database3.Best_std;
        % data_std4(1,index) = database4.Best_std;
        % data_std5(1,index) = database5.Best_std;
        % data_std6(1,index) = database6.Best_std;
        % %% Plot figure
        % if dim <= 30
        %     zzz=[0:5:NFEmax];
        % else
        %     zzz=[100:20:NFEmax];
        % end
        % zzz(zzz==0) = 1;
        % 
        % figure(index)
        % fushu_index = [1, 2, 7, 8, 9, 10, 12, 13, 14];
        % % if index==6
        % if ismember(index, fushu_index)
        %     test=convergence6{1,index};
        %     plot(zzz,test(zzz),'-r','LineWidth',5);
        %     hold on
        %     test=convergence7{1,index};
        %     plot(zzz,test(zzz),'-b','LineWidth',5);
        %     hold on
        %     test=convergence8{1,index};
        %     plot(zzz,test(zzz),'-k','LineWidth',5);
        %     hold on
        %     test=convergence9{1,index};
        %     plot(zzz,test(zzz),'-g','LineWidth',5);
        %     hold on
        %     % test=convergence5{1,index};
        %     % plot(zzz,test(zzz),'-r','LineWidth',1.5);
        %     % hold on
        %     % test=convergence6{1,index};
        %     % plot(zzz,test(zzz),'-c','LineWidth',1.5);
        %     % hold on
        % 
        %     legend('SAGPE','LSADE-dynamic','AutoSAEA','IDRCEA')
        %     xlabel( 'Number of function evaluations' )
        %     ylabel( 'Average current best' )
        %     %             title('Ellipsoid-10D','FontSize',16)
        % 
            s1=num2str(dim);
            s2='D';
            s3='_';
            s4 = 'fun';
            s5 = num2str(index);
            s6='_run';
            s7=num2str(reps);
        %     s12 = 'CE2005-SAGPE+LSADE-dynamic+AutoSAEA+IDRCEA_';
        %     filename = strcat(s12,s1,s2,s3,s4,s5,s6,s7);
        %     saveas(gca,filename,'fig');         %保存多个图片
        % else
        %     test=log10(convergence6{1,index});
        %     plot(zzz,test(zzz),'-r','LineWidth',5);
        %     hold on
        %     test=log10(convergence7{1,index});
        %     plot(zzz,test(zzz),'-b','LineWidth',5);
        %     hold on
        %     test=log10(convergence8{1,index});
        %     plot(zzz,test(zzz),'-k','LineWidth',5);
        %     hold on
        %     test=log10(convergence9{1,index});
        %     plot(zzz,test(zzz),'-g','LineWidth',5);
        %     hold on
        %     % test=log10(convergence5{1,index});
        %     % plot(zzz,test(zzz),'-m','LineWidth',1.5);
        %     % hold on
        %     % test=log10(convergence6{1,index});
        %     % plot(zzz,test(zzz),'-c','LineWidth',1.5);
        %     % hold on
        % 
        %     legend('SAGPE','LSADE-dynamic','AutoSAEA','IDRCEA')
        %     xlabel( 'Number of function evaluations' )
        %     ylabel( 'Average current best (log)' )
        % 
            s1=num2str(dim);
            s2='D';
            s3='_';
            s4 = 'fun';
            s5 = num2str(index);
            s6='_run';
            s7=num2str(reps);
        %     s12 = 'CE2005-SAGPE+LSADE-dynamic+AutoSAEA+IDRCEA_';
        %     filename = strcat(s12,s1,s2,s3,s4,s5,s6,s7);
        %     saveas(gca,filename,'fig');         %保存多个图片
        % end

    end
    s8 = 'SA-NeGPE';
    s9 = 'SAMSO+SAHO+FSAPSO';
    s10 = '20240617-SAGPE-th=1e-5';
    s11 = 'IDRCEA_';
    s12 = 'CE2005-SAGPE+LSADE-dynamic+AutoSAEA+IDRCEA_';
    randomData = {EA1_Database, EA2_Database, EA3_Database};
    Filename = strcat(s1,s2,s6,s7);
    save(Filename,'randomData')

    % randomData = {EA5_Database};
    % Filename = strcat(s1,s2,s6,s7,s9);
    % save(Filename,'randomData')

    % randomData = {EA6_Database};
    % Filename = strcat(s1,s2,s6,s7,s8);
    % save(Filename,'randomData')
    % %%
    %
    % % A = [data_mean1; data_mean2; data_mean3; data_mean5; data_mean4];
    % % B = [data_std1; data_std2; data_std3; data_std5; data_std4];
    % A = [data_mean1];
    % B = [data_std1];
    % %     Obj = [A ; B];
    % for i = 1 : size(A,1)
    %     for j = 1 : size(A,2)
    %         a = num2str(A(i,j));
    %         b = num2str(B(i,j));
    %         str1 = convertCharsToStrings(a);
    %         str2 = convertCharsToStrings(b);
    %         u = '/';
    %         v = '&';
    %         r = '\\';
    %
    %         %         o = '(';
    %         %         p = ')';
    %         if i == size(A,1)
    %             newStr(i,j) = append(str1, u, str2, ' ', r);
    %         else
    %             newStr(i,j) = append(str1, u, str2, ' ', v);
    %         end
    %     end
    % end
    % t1 = 'data';
    % t2 = '.xlsx';
    % %     for i = 1 : size(A,1)
    % %         newStr1(i,:) = ['F';s5 ; newStr(i,:)'];
    % %     end
    % filename = strcat(t1,s3,s1,s2,s6,s7,t2);
    % %         filename = 'data.xlsx';
    % xlswrite(filename,newStr')  %保存为excel文件
    %     clear;
    %     close all;
    % end
end
%%
% randomData_1 = load("20240617-SAGPE-th=1-NFE-NFEmax.mat");
% randomData_2 = load("20240617-SAGPE-th=1.mat");
% 
% for i = 1 : 25
%     A(i) = randomData_1.EA6_Database{1,i}.Best_mean < randomData_2.EA6_Database{1,i}.Best_mean;
% end
% randomData{1,1}{1,8}.convergence{1,1} = randomData{1,1}{1,8}.convergence{1,1} + 10.9751;




