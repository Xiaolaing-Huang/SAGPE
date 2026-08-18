clc; clear;close all;

s=tic;
reps=1; %重复次数
dim=10;  %维度
global initial_flag;
for index =1  
    initial_flag=0;
    disp(['开始计算优化问题的序号为：',num2str(index)])
    fun = benchmark(index,dim);       %测试函数
    if dim < 30
        NFEmax=11*dim;
    else
        NFEmax=1000;
    end

    lb=fun.lb;ub=fun.ub;D=fun.dim;
    lower_bound=lb*ones(1,D);upper_bound=ub*ones(1,D);

    t0=cputime;
    Dat.func =fun.fnc;                              % 结构体Dat=struct('myFN','designspace','ndv')
    Dat.designspace = [lb;ub]*ones(1,D);  %搜索空间
    Dat.ndv = D;

    for rep=1:reps
        %% 初始化样本设计create DOE
        %         if D<30
        %             k=40;  % 样本数目
        %         elseif (D>=30)&&(D<=50)
        %             k=60;
        %         elseif D>50
        %             k=120;
        k=2*D;
        %         end
        disp(['开始循环的次数为：',num2str(rep)])
        Dat.npoints =k;
        Doe=@DOELHS;       %抽样方法
        [trainx, trainf]=our_initial(Dat,Doe);   %初始化样本

        [~, ind ]=sort(trainf);               %升序排序

        pop=trainx(ind(1:k),:);
        fpop=trainf(ind(1:k));           %从初始样本中选取适应度最好的k个点作为初始种群的适应度值
        fpbest=fpop;                               %确定个体极值
        gbest=trainx(ind(1),:);          %初始全局极值点
        fgbest=fpbest(1);                %初始全局极值
        Flag=1;
        NFE=k;

        %         if D<=30
        %             top=2*D;  % 局部模型样本数目
        %         else
        %             top=0.1*D; %top=0.1*k;
        %         end
        top=2*D;
        fNFE(rep:NFE)=fgbest;
        dlta=min(sqrt(0.000001^2*D),0.00005*sqrt(Dat.ndv)*min(Dat.designspace(2,:)-Dat.designspace(1,:)));   %阈值
        g1=0;g2=0;g3=0;g4=0;g5=0;g6=0;     G1=0;G2=0;G3=0;
        %% 生成初始预测种群
        F=0.7;                    %Scaling factor or mutation factor,the value range is（0,1.2]
        CR=0.7;                   %Crossover factor
        th=0.01;                   %Difference threshold
        originPop(1)={pop};          %取预定数量的最好的粒子作为GPE的第一代种群
        for I=2:3
            %% Mutation operator
            %The non-equal three individuals randomly selected from the population to generate a mutation individual
            for i=1:k
                Pop_list=randperm(k);
                Pop_list(find(Pop_list==i))=[];
                %                 Mutant(i,:)=pop(1,:)-F*(pop(Pop_list(2),:)-pop(Pop_list(3),:));
                Mutant(i,:)=pop(Pop_list(1),:)+F*(pop(Pop_list(2),:)-pop(Pop_list(3),:));

                %         for i=1:k
                %             A = 1:k;A(i)=[]; j = A(randi(k-1));
                %             Step = trainx(i,:) - trainx(j,:);
                %             if trainf(j)< trainf(i)
                %                 Step = -Step;
                %             end
                %
                %             %                     w=rand(1,D).*Step;
                %             Mutant(i,:)= trainx(i,:) + rand(1,D).*Step;


            end
            for i=1:k
                for j=1:D
                    if Mutant(i,j)<lb||Mutant(i,j)>ub     %Make sure that individuals are in the setting bounds.
                        Mutant(i,j)=lb+(ub-lb)*rand;
                    end
                end
            end
            %% Crossover operator
            %Intersect the target individual and its corresponding mutation individual to generate trial individual of the target individual.
            for i=1:k
                for j=1:D
                    r=randperm(D);
                    if rand<=CR||j==r(1)
                        trialPop(i,j)=Mutant(i,j);
                    else
                        trialPop(i,j)=trainx(i,j);
                    end
                end
            end
            originPop(I)={trialPop};                              %Store the second, third generation population

        end
        %%   开始循环
        while NFE<NFEmax

            if Flag==1                         %全局搜索阶段
                model_global = cubisRBF( trainx , trainf );     %构建全局RBF模型
                estimate_G= model_global.predictor(pop);     %先用RBF模型评估各粒子的适应度值
                %                 [val, ind_G ]=sort(estimate_G);               %升序排序

                t=0.01-(NFE/NFEmax)*0.01;
                Pop_list1=randperm(k);
                Pop_list2=randperm(k);
                Pop_list3=randperm(k);
                %% The reproduction operator of GPEA.
                for i=1:k
                    for j=1:D
                        X0=[originPop{1,1}(Pop_list1(i),j),originPop{1,2}(Pop_list2(i),j),originPop{1,3}(Pop_list3(i),j)];
                        if abs(max(X0)-min(X0))<th
                            trialPop(i,j)=X0(3)+t*2*abs(max(X0)-min(X0))*(rand-0.5); G1=G1+1;               %Random perturbation model
                        elseif abs(X0(1)-X0(2))<th||abs(X0(1)-X0(3))<th||abs(X0(2)-X0(3))<th
                            trialPop(i,j)=(4*X0(3)+X0(2)-2*X0(1))/3;     G2=G2+1;                           %Linear fitting model
                        else
                            a=2*(X0(2)-X0(3))/(X0(2)+X0(3));                                        %The grey developmental coefficient, Eq. (2) in the paper
                            b=2*(X0(1)*X0(2)+X0(2)^2-X0(1)*X0(3))/(X0(2)+X0(3));                    %The grey control parameter, Eq. (2) in the paper
                            trialPop(i,j)=(1-exp(a))*(X0(1)-b/a)*exp(-3*a);   G3=G3+1;                      %The even grey model, Eq. (4)  and  Eq. (5)  in the paper
                            if  trialPop(i,j)<lb||trialPop(i,j)>ub
                                trialPop(i,j)=lb+(ub-lb)*rand;
                            end
                        end
                    end
                end

                pop=originPop{1,3};
                predy_G = model_global.predictor(trialPop);
                judge=pop;    judge_trial=trialPop;        data=trialPop;      %设置临时变量
                for i=1:k
                    if predy_G(i)<estimate_G(i)               %整体上优于父代粒子
                        pop(i,:)=trialPop(i,:);
                    elseif predy_G(i) > estimate_G(i)
                        Step =  judge_trial(i,:) - gbest;     %此类型粒子向当前最优点学习
                        Step =-Step;                               %
                        trialPop(i,:)= judge_trial(i,:) + rand(1,D).*Step;
                    end
                end

                originPop(1,4)={pop};                          %Generate the true population
                originPop=originPop(2:4);                      %Update the population chain to produce offspring
                predy_G = model_global.predictor(trialPop);
                %% 选取预测适应度值最好的粒子进行适应度评估
                [~,ind]=min(predy_G);

                fnew=Dat.func( trialPop(ind,:));  g2=g2+1;     %对预测适应度值最好的粒子进行适应度评估
                trainx=[ trainx; trialPop(ind,:)]; trainf=[trainf;fnew];    %加入数据库
                NFE=NFE+1; fNFE(rep,NFE)=min(trainf);

                if fnew<fgbest
                    fgbest=fnew;gbest=trialPop(ind,:);g1=g1+1;
                else
                    Flag=0;
                end
            end
            %% 局部搜索上边界线
            if Flag==0
                [~, ind ]=sort(trainf);               %升序排序
                pop_local=trainx(ind(1:top),:);
                fpop_local=trainf(ind(1:top));     %从数据库中选取适应度最好的top个点训练局部模型

%                 kriging_localmodel = kriging_theta_train(pop_local,fpop_local,lower_bound,upper_bound,1*ones(1,D),0.000001*ones(1,D),100*ones(1,D));
%                [estimate_L,~] = kriging_predictor(trialPop,kriging_localmodel,pop_local,fpop_local,lower_bound,upper_bound);

                model_local = cubisRBF( pop_local , fpop_local );     %构建局部RBF模型
                estimate_L= model_local.predictor(pop);     %先用RBF模型评估各粒子的适应度值

                t=0.01-(NFE/NFEmax)*0.01;
                Pop_list1=randperm(k);
                Pop_list2=randperm(k);
                Pop_list3=randperm(k);
                %% The reproduction operator of GPEA.
                for i=1:k
                    for j=1:D
                        X0=[originPop{1,1}(Pop_list1(i),j),originPop{1,2}(Pop_list2(i),j),originPop{1,3}(Pop_list3(i),j)];
                        if abs(max(X0)-min(X0))<th
                            trialPop(i,j)=X0(3)+t*2*abs(max(X0)-min(X0))*(rand-0.5);                %Random perturbation model
                        elseif abs(X0(1)-X0(2))<th||abs(X0(1)-X0(3))<th||abs(X0(2)-X0(3))<th
                            trialPop(i,j)=(4*X0(3)+X0(2)-2*X0(1))/3;                                %Linear fitting model
                        else
                            a=2*(X0(2)-X0(3))/(X0(2)+X0(3))*0.1*t;                                        %The grey developmental coefficient, Eq. (2) in the paper
                            b=2*(X0(1)*X0(2)+X0(2)^2-X0(1)*X0(3))/(X0(2)+X0(3))*0.1*t;                    %The grey control parameter, Eq. (2) in the paper
                            trialPop(i,j)=(1-exp(a))*(X0(1)-b/a)*exp(-3*a);                         %The even grey model, Eq. (4)  and  Eq. (5)  in the paper
                            if  trialPop(i,j)<lb||trialPop(i,j)>ub
                                trialPop(i,j)=lb+(ub-lb)*rand;
                            end
                        end
                    end
                end
                pop=originPop{1,3};
                predy_L= model_local.predictor(trialPop);     %RBF模型评估各粒子的适应度值
                %                   [predy_L,MSE] = predict( model_local, trialPop );
%                 [predy_L,~] = kriging_predictor(trialPop,kriging_localmodel,pop_local,fpop_local,lower_bound,upper_bound);

                for i=1:k
                    if predy_L(i)<estimate_L(i)
                        pop(i,:)=trialPop(i,:);
                    end
                end
                originPop(1,4)={pop};
                originPop=originPop(2:4);

                [~, ind ]=sort(predy_L);               %升序排序
                PLbest=trialPop(ind(1),:);            %局部模型预测最优点
                d=min(sqrt(sum((repmat(PLbest,size(trainx,1),1)-trainx).^2,2)));
                if d>dlta
                    fPLbest=Dat.func(PLbest); g4=g4+1;    %精确评估种群预测最优粒子
                    trainx=[trainx;PLbest]; trainf=[trainf;fPLbest];    %加入数据库
                    NFE=NFE+1;fNFE(rep,NFE)=min(trainf);
                    if fPLbest<fgbest
                        fgbest=fPLbest;g3=g3+1;
                    else
                        Flag=1;
                    end
                else
                    Flag=1;
                end
            end
        end
        run_time(rep,1)=toc(s);
        fy(rep,1)=fgbest;
        t1=cputime-t0;
    end
    Toall_run_time(1,index)={run_time};
    Toall_BestFitss(1,index)={fy};
    MBest(1,index)=mean(fy);
    SBest(1,index)=std(fy);
    [BBest(1,index),xh1]=min(fy);
end