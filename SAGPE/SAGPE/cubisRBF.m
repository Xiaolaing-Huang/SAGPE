classdef cubisRBF
    %UNTITLED 此处显示有关此类的摘要
    %   此处显示详细说明
    
    properties
        centers;
        lambda;
        b;
    end
    
    methods
        function obj = cubisRBF(x,y)
            %UNTITLED 构造此类的实例
            %   此处显示详细说明
            
            centers = x;
            [nc,D] = size(x);
            
            dis = pdist2(x,centers);
            RF = dis.^3;
            
            P = [x,ones(nc,1)];
            
            X_u = [RF,P];
            X_v = [P',zeros(D+1,D+1)];

            X = [RF,P; P',zeros(D+1,D+1)];
            Y = [y; zeros(D+1,1)];
            
            if rank(P) == D+1
%                 parameters = X \ Y;     
                  parameters=lsqminnorm(X,Y);   %最小二乘法
            else
                  parameters = pinv(X)* Y;
            end
            
%             parameters = (X'*X)^-1*X'*Y;
% 
            obj. centers = centers;
            obj. lambda  = parameters(1:nc);
            obj. b       = parameters((nc+1):end);
            
            
        end
        
        function value = predictor(obj,dec)
            %METHOD1 此处显示有关此方法的摘要
            %   此处显示详细说明
            n   = size(dec,1);
            dis = pdist2(dec,obj.centers);
            RF  = dis.^3;
            P   = [dec,ones(n,1)];
            aa = RF * obj.lambda;
            bb = P * obj.b;
            value = RF * obj.lambda + P * obj.b;
            
        end
    end
end

