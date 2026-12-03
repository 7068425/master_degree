%利用秩特性进行帧同步和码长识别
%created by cyy，2021-06-21
%识别原理：
function [frameHeader,me]= Ident_main(n,k,CodeChoice) %CodeChoice = 2;%1-RS,2-BCH
fsetforBchIdent = fSetforBchIdent();
m=log2(n+1);
prim = primpoly(m,'all');
primChoose = prim(2);
%% 以下几个参数根据需要修改
SNR = 5;
N = 10;%训练次数
begRadom = 4;%相当于比特offset =（begRadom-1）位
%%
accuracy_m = zeros();accuracy_f = zeros();accuracy_px = zeros();accuracy_gx = zeros();
sf = zeros(1,length(SNR)); %存储帧头正确识别数据
sz = zeros(1,length(SNR)); %存储因接收数据不够引起的无法识别错误数量
sm = zeros(1,length(SNR)); %存储m准确识别的次数
sp = zeros(1,length(SNR)); %存储p(x)准确识别的次数
sg = zeros(1,length(SNR)); %存储g(x)准确识别的次数
N_snNum = zeros(1,length(SNR));%统计特定信噪比下最小秩不唯一的个数
NsnyNum = zeros(1,length(SNR));%统计最小秩不唯一时，通过码重分布可以准确识别的个数
[BER,~] = fsetforBchIdent.SNRtoBER(n,SNR,CodeChoice);
T = table;
%% 
for l = 1:length(SNR)
    for num = 1:N
        tic
        [x_binMsg,msgReHardDecision,x_bin_With_noise,reliablity,pp,realposition, realt,~] = fsetforBchIdent.msgIntercepted(n,k,50,primChoose,SNR(l),CodeChoice,begRadom);
        msgRxRank=zeros();
        accuracy_id = zeros();
        flag = 0;
        for me = 4:8
            if me>m
                break;
            end
            ne = 2^me-1;
            if CodeChoice == 1%RS
                mne = me*ne;
            elseif CodeChoice == 2%BCH
                mne = ne;
            end
            BENperCodeword = ceil(BER(l) * mne);%BENperCodeword每个码字中的错误个数
            for beg = mne-8:mne %理论上是0:mne，此处这样设置可适当减少些遍历次数
                %注意：FindGoodCode函数内部Nchoose = ceil(M*(1-BER)^mne/2)可能需要调整
                %方式-如果能提供的码字足够多且信道还不错，用2就行；相反如果信道环境较差，要除以个较大的数，一般可换成3
                [T1,msgRxHardDecisionReconstrct,d] = fsetforBchIdent.FindGoodCode(x_binMsg,msgReHardDecision,x_bin_With_noise,reliablity,pp,beg,me,mne,BENperCodeword,CodeChoice,BER(l));
                %% 码字个数的要求
                id1 = T1.ID{4,:};
                id = cell2mat(id1);
                T.ID{me-2,beg} = {id};%记录所有选出的码字
                if CodeChoice == 1 && length(id) < me%RS码，要求选择的码字最少要me个，否则则要宣布需重新识别
                    msgRxRank(me-2,beg) = inf; flag = 1;
                    break;
                end
                if CodeChoice == 2 && isempty(id)%BCH码，如果选择码字个数为空则宣布需重新识别
                    msgRxRank(me-2,beg) = inf; flag = 1;%代表接收码字不够
                    break;
                end
                accuracy_id(me-2,beg) = d;
                msgRxRank(me-2,beg) = fsetforBchIdent.solveRank(id,msgRxHardDecisionReconstrct,me,mne);
            end
%             tabulate(T.ID(4,:))%检测哪种方式选出的码字可靠
        if flag == 1    
            sz(l) = sz(l) +1;
            break;
        else
            r_m = msgRxRank(me-2,:);
            [y, index,snNum] = fsetforBchIdent.analyseRank(r_m,me,mne,msgReHardDecision);
            if y ~= 0%y=0说明秩小于mne-4的个数不够，也就是当前me估计不准确，需进行下一步遍历
                position = y(index);
                frameHeader = mne-position+2;
                if frameHeader>mne
                    frameHeader = frameHeader - mne;
                end
                if me == m
                    N_snNum(l) = N_snNum(l) + snNum; 
                    fprintf('the value of m is %d\n',me);
                    sm(l) = sm(l) + 1;
                    if frameHeader == begRadom
                        if snNum == 1%说明秩不唯一，具体可以参考fsetforBchIdent.analyseRank函数
                            NsnyNum(l) = NsnyNum(l) + 1;
                        end
                        fprintf('the value of Frame header is %d\n',frameHeader);
                        sf(l) = sf(l)+1;
                        id_for_GFFT = T.ID{me-2,position}{1,1};
                        msgRe = fsetforBchIdent.findmsgReReshapeForGFFT(ne,mne,msgReHardDecision,position,id_for_GFFT,CodeChoice);
                        [PrimPolyIdentify,genpolynomial,spx,sgx]= fsetforBchIdent.RsIdent_px(me,msgRe,CodeChoice,realposition, realt,primChoose);
                        if spx == 1
                            sp(l) = sp(l)+spx;
                            fprintf('the value of primitive polynomial is %d\n',PrimPolyIdentify);
                        end
                        if sgx == 1
                            sg(l) = sg(l)+sgx;
                            fprintf('the value of generator polynomial is %d\n',genpolynomial);
                        end
                    end
                end
                break;
            end
        end
        end
        toc
    end
    accuracy_m(l) = sm(l)/(num-sz(l));%(num-sr(l));
    accuracy_f(l) = sf(l)/(num-sz(l));%(num-sr(l));    
    accuracy_px(l) = sp(l)/(num-sz(l));%(num-sr(l));%注意：BCH码识别和p(x)无关，因此不考虑这个参数
    accuracy_gx(l) = sg(l)/(num-sz(l));%(num-sr(l));   
end
end
