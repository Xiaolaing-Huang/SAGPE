function [database,convergence]=SALGPO_RBF(fun,reps,NFEmax,index)

s=tic;
lb=fun.lb;ub=fun.ub;D=fun.dim;
lower_bound=lb*ones(1,D);upper_bound=ub*ones(1,D);

t0=cputime;
Data.func =fun.fnc;                              % 结构体Data=struct('myFN','designspace','ndv')
Data.designspace = [lb;ub]*ones(1,D);  %搜索空间
Data.ndv = D;
up_learn_logic = [];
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
    disp(['正在测试的函数序号为：',num2str(index),'  ;    SALGPO_RBF开始独立运行的次数为：',num2str(rep)])
    Data.npoints =k;
    Doe=@DOELHS;       %抽样方法
    [trainx, trainf]=our_initial(Data,Doe);   %初始化样本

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

    fNFE(rep,1:NFE)=fgbest;
    dlta=min(sqrt(0.000001^2*D),0.00005*sqrt(Data.ndv)*min(Data.designspace(2,:)-Data.designspace(1,:)));   %阈值
    g1=0;g2=0;g3=0;g4=0;g5=0;g6=0;     G1=0;G2=0;G3=0;
    %% 生成初始预测种群
    F=0.7;                    %Scaling factor or mutation factor,the value range is（0,1.2]
    CR=0.7;                   %Crossover factor
    th=1e-5;                   %Difference threshold
    originPop(1)={pop};          %取预定数量的最好的粒子作为GPE的第一代种群
    for I=2:3
        %% Mutation operator
        %The non-equal three individuals randomly selected from the population to generate a mutation individual
        for i=1:k
            Pop_list=randperm(k);
            Pop_list(find(Pop_list==i))=[];
            %                 Mutant(i,:)=pop(1,:)-F*(pop(Pop_list(2),:)-pop(Pop_list(3),:));
            Mutant(i,:)=pop(Pop_list(1),:)+F*(pop(Pop_list(2),:)-pop(Pop_list(3),:));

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
            g2=g2+1;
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
            [val,~]=min(predy_G);
            judge=pop;    judge_trial=trialPop;        data=trialPop;      %设置临时变量
            learn_num = 0;
            no_learn_num = 0;
            for i=1:k
                if predy_G(i)<estimate_G(i)               %整体上优于父代粒子
                    pop(i,:)=trialPop(i,:);
                    no_learn_num = no_learn_num + 1;
                elseif predy_G(i) > estimate_G(i)
                    Step = gbest - judge_trial(i,:);     %此类型粒子向当前最优点学习
                    trialPop(i,:)= judge_trial(i,:) + rand(1,D).*Step;
                    learn_num = learn_num + 1;
                end
            end
            temp_predy_G = predy_G;
            data_learn_num(rep, NFE) = learn_num;

            originPop(1,4)={pop};                          %Generate the true population
            originPop=originPop(2:4);                      %Update the population chain to produce offspring
            predy_G = model_global.predictor(trialPop);

            logical_index = predy_G < temp_predy_G;
            logical_index_1 = min(predy_G) < val;
            mmm(g2) = logical_index_1;
            count_1 = sum(logical_index_1);
            count = sum(logical_index);
            data_learn_up_num(rep, NFE) = count;
            up_per(NFE) = count/learn_num;
            up_per_1(NFE) = count_1/learn_num;   %学习后找到比没学习之前预测适应度值更好的个体

            %% 选取预测适应度值最好的粒子进行适应度评估
            [~,ind]=min(predy_G);
            
            fnew=Data.func(trialPop(ind,:));      %对预测适应度值最好的粒子进行适应度评估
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
            g4=g4+1;
            [~, ind ]=sort(trainf);               %升序排序
            pop_local=trainx(ind(1:top),:);
            fpop_local=trainf(ind(1:top));     %从数据库中选取适应度最好的top个点训练局部模型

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
                        a=2*(X0(2)-X0(3))/(X0(2)+X0(3));                                        %The grey developmental coefficient, Eq. (2) in the paper
                        b=2*(X0(1)*X0(2)+X0(2)^2-X0(1)*X0(3))/(X0(2)+X0(3));                    %The grey control parameter, Eq. (2) in the paper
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
            %                   [predy_L,~] = kriging_predictor(trialPop,model_local,pop_local,fpop_local,lower_bound,upper_bound);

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
            % if d>dlta
                fPLbest=Data.func(PLbest);     %精确评估种群预测最优粒子
                trainx=[trainx;PLbest]; trainf=[trainf;fPLbest];    %加入数据库
                NFE=NFE+1;fNFE(rep,NFE)=min(trainf);
                if fPLbest<fgbest
                    fgbest=fPLbest;
                    gbest=PLbest;
                    g3=g3+1;
                else
                    Flag=1;
                end
            % else
            %     Flag=1;
            % end
        end
    end
    run_time(rep,1)=toc(s);
    fy(rep,1)=fgbest;
    t1=cputime-t0;
    Global_search_NFE(rep,1)=g2;
    Global_search_NTI(rep,1)=g1;
    Local_search_NFE(rep,1)=g4;
    Local_search_NTI(rep,1)=g3;
    % up_learn_logic = [up_learn_logic, mmm];
end
database.Toall_run_time={run_time};
database.Toall_BestFitss(1,index)={fy};
database.convergence={mean(fNFE)};
database.Best_mean=mean(fy);
database.Best_min=min(fy);
database.Best_max=max(fy);
database.Best_std=std(fy);
database.Global_search_NFE_mean=mean(Global_search_NFE);
database.Global_search_NTI_mean=mean(Global_search_NTI);
database.Local_search_NFE_mean=mean(Local_search_NFE);
database.Lobal_search_NTI_mean=mean(Local_search_NTI);

convergence(1,index)={mean(fNFE)};