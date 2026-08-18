function[trainx trainf]=my_initial(Dat,Doe)
%根据样本点个数、实验设计方法、问题信息设计初始样本点
switch func2str(Doe)       %func2str()：该函数将Doe函数句柄转换成字符串
    
    case 'DOEOLHS'       %最优拉丁超立方设计
        npoints=Dat.npoints;
        ndv=Dat.ndv;
        method= 'ESEA';
        LHS = DOEOLHS(npoints, ndv, method);
        LHS = ScaleVariable(LHS, [0 1]'*ones(1,Dat.ndv), Dat.designspace);
        trainx=LHS;
        trainf=feval(Dat.myFN, trainx);
        
    case 'DOETPLHS'       %平移拉丁超立方设计
        npoints=Dat.npoints;
        ndv=Dat.ndv;
        LHS =DOETPLHS(npoints, ndv);
        LHS = ScaleVariable(LHS , [0 1]'*ones(1,Dat.ndv), Dat.designspace);
        trainx=LHS;
        trainf=feval(Dat.myFN, trainx);
    case 'DOELHS'       %拉丁超立方设计
        npoints=Dat.npoints;
        ndv=Dat.ndv;
        LHS =DOELHS(npoints, ndv,5);
        LHS = ScaleVariable(LHS , [0 1]'*ones(1,Dat.ndv), Dat.designspace);
        trainx=LHS;
        for i=1:length(trainx)
%           trainf(i,:)=feval(Dat.myFN.fnc, trainx(i,:));
            trainf(i,:)=feval(Dat.func, trainx(i,:));
%         trainf(i,:)=Dat.func( trainx(i,:));
        end
        
end


        
