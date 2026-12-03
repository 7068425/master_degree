function fsetforBchIdent = fSetforBchIdent()
    fsetforBchIdent.zeroIdent = @zeroIdent;%鎵惧嚭棰戣氨锛圡*n鐨勭煩闃碉級涓繛闆朵綅缃紝骞惰繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
    fsetforBchIdent.zeroIdentforeachcode = @zeroIdentforeachcode;%鐩告瘮浜巣eroIdent锛屽浜嗕釜鍒ゅ喅鍑嗗垯锛屼互閫夊嚭姝ｇ‘鐨刴
    fsetforBchIdent.zeroIdentforM = @zeroIdentforM;%鐩告瘮浜巣eroIdent锛屽浜嗕釜鍒ゅ喅鍑嗗垯锛屼互閫夊嚭姝ｇ‘鐨刴
    fsetforBchIdent.SNRtoBER = @SNRtoBER;%信噪比到误码率的转换，以及输出识别所需的最少那字
    fsetforBchIdent.msgIntercepted = @msgIntercepted;%截取信息并初步给定每一个比特可靠度
    fsetforBchIdent.FindGoodCode = @FindGoodCode;%根据软信息寻求可靠度较高的码
    fsetforBchIdent.solveRank = @solveRank;
    fsetforBchIdent.analyseRank = @analyseRank;
    fsetforBchIdent.weightAnalyse = @weightAnalyse;
    fsetforBchIdent.RsIdent_px = @RsIdent_px;
    fsetforBchIdent.findmsgReReshapeForGFFT = @findmsgReReshapeForGFFT;%寻找好码，然后执行GFFT运算
    
    fsetforBchIdent.gfConjugateroot = @gfConjugateroot;%鎵惧嚭鎸囧畾浼界綏鍗庡煙涓婄粰瀹氬箓鎸囨暟涓瓨鍦ㄧ殑鍏辫江鏍瑰拰瀵瑰簲鐨勬渶灏忓椤瑰紡
    fsetforBchIdent.Table = @Table;
    fsetforBchIdent.alpha_ij = @alpha_ij;
    fsetforBchIdent.GFFT1 = @GFFT1;
    fsetforBchIdent.GFFT = @GFFT;
    fsetforBchIdent.GFFTDepart = @GFFTDepart;%% 璁＄畻鎸囧畾鍒楃殑浼界綏鍗庨璋?
    fsetforBchIdent.vectorPadding = @vectorPadding;%%涓や釜涓嶅悓澶у皬鐨勮鍚戦噺鎷兼帴
    fsetforBchIdent.tableCell2mat = @tableCell2mat;
    fsetforBchIdent.switchminpoly = @switchminpoly;
    fsetforBchIdent.genpolyroot = @genpolyroot;
    fsetforBchIdent.mmdTestGamma = @mmdTestGamma;
    fsetforBchIdent.rbf_dot = @rbf_dot;
    fsetforBchIdent.generate_xinxi = @generate_xinxi;
    fsetforBchIdent.rsEncode = @rsEncode;
    fsetforBchIdent.bchEncode = @bchEncode;
    fsetforBchIdent.GFFT_RS = @GFFT_RS;
    fsetforBchIdent.GFFT_BCH = @GFFT_BCH;
    fsetforBchIdent.findZeros = @findZeros;%鎵惧嚭鐭╅樀涓寚瀹氬垪鍐呭叕鍏辩殑闆跺潡
    fsetforBchIdent.gf2dec = @gf2dec;%Convert a Galois Field Array into a Decimal Array.
    fsetforBchIdent.initialIdentify_m = @initialIdentify_m;
    fsetforBchIdent.dichotomyIdentify_m = @dichotomyIdentify_m;
    fsetforBchIdent.FindRank = @FindRank;
    fsetforBchIdent.FindThreePosition = @FindThreePosition;
    fsetforBchIdent.bit2Dec = @bit2Dec;
    fsetforBchIdent.RankRandomBinMat = @RankRandomBinMat;%求随机二进制矩阵秩的分布
end

function [startPosition,t] = zeroIdent(Data)%鎵惧嚭棰戣氨锛圡*n鐨勭煩闃碉級涓繛闆朵綅缃紝骞惰繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
%     global tao;
    [row,~] = size(Data);
%     for k=1:col
%        colZero(k) = length(find(Data(:,k)==0));
%     end
    sj=[]; lj=[]; t1=[];
    for i = 1:row%涓?琛岃鐨勬壘0
       sy = find(Data(i,:) ==0);%sy涓褰曠浉搴旇0鐨勪綅缃?
%        totalindex = [totalindex sy];
       if length(sy)>1%浠ヤ笅鏄壘鍑鸿繛闆堕暱搴j鍜岃繛闆朵腑绗竴涓?0鐨勪綅缃畇j
           l = diff([0 (diff(sy)==1) 0]);
           a = find(l==1);
           l = find(l==-1)-a+1;
           sj1 = sy(a);
           sj = [sj sj1];
           lj = [lj l];
       end
    end
if ~isempty(sj)
    sjTable = unique(sj);%缁熻鎵?鏈夎涓瓨鍦ㄨ繛闆舵儏鍐垫椂 绗竴涓浂鐨勪綅缃?
    sjFreq = zeros(1,length(sjTable));
    for j = 1: length(sjTable)
        sjFreq(j) = length(find(sj == sjTable(j)));%缁熻鎵?鏈夎涓搴旂殑杩為浂闀垮害
    end
    Sj = sjTable'; Freq = sjFreq';
    sjT =table(Sj,Freq);
    ss=find(sjFreq == max(sjFreq));
    beginPosition = sjTable(ss);%鎵惧嚭鏈?澶ч鐜囩殑鍒濆杩為浂浣嶇疆锛堝彲鑳藉瓨鍦ㄥ涓?傛墍浠ヤ笅闈㈣绔嬩簡寰幆锛?
        for z = 1:length(beginPosition)
            position = find(sj == beginPosition(z));
            ljTable = unique(lj(position));%鎵惧嚭鍚屼竴涓垵濮嬭繛闆朵綅缃笅瀵瑰簲鐨勮繛闆堕暱搴︼細姣斿锛屽彲鑳藉垵濮嬭繛闆朵綅缃兘鏄?6锛屼絾杩為浂闀垮害鍒嗗埆鏄?3,鍜?4锛屾墍浠ヤ篃瑕佸惊鐜?
            ljFreq = [];
            for i = 1: length(ljTable)
                ljFreq(i) = length(find(lj(position) == ljTable(i)));%缁熻杩為浂闀垮害鐨勯鐜?
            end
            nmaxljFreq = find(ljFreq == max(ljFreq));%找出频率最大时所对应的lj的情况
            if (length(nmaxljFreq)~=1)%这个是sj相同情况下，不同长度的lj频率也相同时，取一个较长的lj
                t1(z) = max(ljTable(nmaxljFreq));
            else
                t1(z) = ljTable(find(ljFreq == max(ljFreq))); %缁熻鍚屼竴涓繛闆朵綅缃笅 鍑虹幇鏈?澶氱殑杩為浂闀垮害
            end
%             Lj = ljTable'; Freq = ljFreq';
%             sjT =table(Lj,Freq);
        end
        startPosition = beginPosition(find(t1 == max(t1)));%Vij鐨勭j鍒楁槸鏈師鍏冪殑j-1娆℃柟锛屽洜姝ゅ噺1 
        t = max(t1);%杩斿洖鏈?澶ц繛闆跺垵濮嬩綅缃拰鏈?澶ц繛闆堕暱搴︼紝鍗宠繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
else
    startPosition = []; t=[];
end

end

function [startPosition,t] = zeroIdentforeachcode(Data)%鎵惧嚭棰戣氨锛圡*n鐨勭煩闃碉級涓繛闆朵綅缃紝骞惰繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
%     global tao;
    [row,~] = size(Data);
    sj=[]; lj=[]; 
    for i = 1:row%涓?琛岃鐨勬壘0
       sy = find(Data(i,:) ==0);%sy涓褰曠浉搴旇0鐨勪綅缃?
%        totalindex = [totalindex sy];
       if length(sy)>1%浠ヤ笅鏄壘鍑鸿繛闆堕暱搴j鍜岃繛闆朵腑绗竴涓?0鐨勪綅缃畇j
           l = diff([0 (diff(sy)==1) 0]);
           a = find(l==1);
           l = find(l==-1)-a+1;
           if ~isempty(l)
               index = find(l==max(l));
               if length(index)==1
                   sj0 = sy(a(index));
                   sj = [sj sj0];
                   l =  max(l);
                   lj = [lj l];
               else
                   sj0=0;
                   sj = [sj sj0];
                   l=0;    
                   lj = [lj l];
               end
           else
               sj0=0;
               sj = [sj sj0];
               l=0;    
               lj = [lj l]; 
           end
       else
            sj0=0;
            sj = [sj sj0];
            l=0;    
            lj = [lj l];
       end
    end
%     aa=sj+lj;
    sjTable = unique(sj);%缁熻鎵?鏈夎涓瓨鍦ㄨ繛闆舵儏鍐垫椂 绗竴涓浂鐨勪綅缃?
    sjTable = sjTable(2:end);
    sjFreq = zeros(1,length(sjTable));
    for j = 1: length(sjTable)
        sjFreq(j) = length(find(sj == sjTable(j)));%缁熻鎵?鏈夎涓搴旂殑杩為浂闀垮害
    end
    Sj = sjTable'; Freq = sjFreq';
    sjT =table(Sj,Freq);
    if ~isempty(Sj)
        ss=find(sjFreq == max(sjFreq));
        beginPosition = sjTable(ss);%鎵惧嚭鏈?澶ч鐜囩殑鍒濆杩為浂浣嶇疆锛堝彲鑳藉瓨鍦ㄥ涓?傛墍浠ヤ笅闈㈣绔嬩簡寰幆锛?
        for z = 1:length(beginPosition)
            position = find(sj == beginPosition(z));
            ljTable = unique(lj(position));%鎵惧嚭鍚屼竴涓垵濮嬭繛闆朵綅缃笅瀵瑰簲鐨勮繛闆堕暱搴︼細姣斿锛屽彲鑳藉垵濮嬭繛闆朵綅缃兘鏄?6锛屼絾杩為浂闀垮害鍒嗗埆鏄?3,鍜?4锛屾墍浠ヤ篃瑕佸惊鐜?
            for i = 1: length(ljTable)
                ljFreq(i) = length(find(lj(position) == ljTable(i)));%缁熻杩為浂闀垮害鐨勯鐜?
            end
            if length(find(ljFreq == max(ljFreq)))==1
                t1(z) = ljTable(find(ljFreq == max(ljFreq))); 
            else
                t1(z) = 0;%缁熻鍚屼竴涓繛闆朵綅缃笅 鍑虹幇鏈?澶氱殑杩為浂闀垮害
            end
%             Lj = ljTable'; Freq = ljFreq';
%             sjT =table(Lj,Freq);
        end
        startPosition = beginPosition(find(t1 == max(t1)))-1;%Vij鐨勭j鍒楁槸鏈師鍏冪殑j-1娆℃柟锛屽洜姝ゅ噺1 
        t = max(t1);%杩斿洖鏈?澶ц繛闆跺垵濮嬩綅缃拰鏈?澶ц繛闆堕暱搴︼紝鍗宠繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
    else
        startPosition=0;t=0;%这两个变量指示为0时说明矩阵中国没有连零现象
    end   
end

function [a,theory,measure,b,c,d,rj,startPosition,t] = zeroIdentforM(Data,rankAlpha_i,theoryZero,detatheoryzero,detath)%鎵惧嚭棰戣氨锛圡*n鐨勭煩闃碉級涓繛闆朵綅缃紝骞惰繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
%    detameasure,th,H,h,ph,Threshold,theory,
    [M,~] = size(Data);
    [row,~] = size(Data);
    sj=[]; lj=[]; t1=[];%flag=0;
    for i = 1:row%涓?琛岃鐨勬壘0
       sy = find(Data(i,:) ==0);%sy涓褰曠浉搴旇0鐨勪綅缃?
%        totalindex = [totalindex sy];
       if length(sy)>1%浠ヤ笅鏄壘鍑鸿繛闆堕暱搴j鍜岃繛闆朵腑绗竴涓?0鐨勪綅缃畇j
           l = diff([0 (diff(sy)==1) 0]);
           a = find(l==1);
           l = find(l==-1)-a+1;
           sj1 = sy(a);
           sj = [sj sj1];
           lj = [lj l];
       end
    end
if ~isempty(sj)
    sjTable = unique(sj);%缁熻鎵?鏈夎涓瓨鍦ㄨ繛闆舵儏鍐垫椂 绗竴涓浂鐨勪綅缃?
    sjFreq = zeros(1,length(sjTable));
    for j = 1: length(sjTable)
        sjFreq(j) = length(find(sj == sjTable(j)));%缁熻鎵?鏈夎涓搴旂殑杩為浂闀垮害
    end
%     Sj = sjTable'; Freq = sjFreq';
%     sjT =table(Sj,Freq);%涓烘柟渚胯瀵熷垪鍑簍able
    
%     sjFreqNormaliz = sjFreq/sum(sjFreq);%褰掍竴鍖?
%     aa = floor(sjFreqNormaliz/0.1);%璁剧疆鍒ゆ柇鏍囧織aa锛屽尯鍒嗚宸?傛瘮濡傚綋me鍒ゆ柇涓嶅噯纭椂锛屼緷鐒朵細瀛樺湪杩為浂鐨勭幇璞★紝浣嗘槸涓嶅悓浣嶇疆寮?濮嬬殑杩為浂涓暟姣旇緝骞冲潎
%     %瀵?0.1鍙栧晢涔嬪悗閮芥槸鏁存暟锛岋紱褰搈e鍒ゆ柇鍑嗙‘鏃讹紝鐩告瘮浜庡叾浠栦綅缃殢鏈哄嚭鐜扮殑杩為浂锛岄浂棰戣氨澶勭殑杩為浂浣嶇疆鍗犲ぇ澶氭暟锛屾墍浠ュ綊涓?鍖栧悗瀵?0.1鍙栦綑宸埆杈冨ぇ锛岄殢鏈鸿繛闆朵綅缃?
%     %缁撴灉鏄?0锛岃?岄璋辫繛缁鐨勪綅缃负鏁存暟銆傛墍浠ュ彲浠ヤ互姝ゆ潵鍒ゆ柇me鏄惁鍒ゆ柇鍑嗙‘銆?
%     if all(aa) == 0 %all 鍑芥暟锛屽垽鏂竴涓煩闃甸噷鏄惁鍏ㄤ负闈為浂鍏冪礌锛屽鏋滄槸(me鍒ゆ柇鏈夎鐨勬儏鍐?)锛岃繑鍥?1
        ss=find(sjFreq == max(sjFreq));
        beginPosition = sjTable(ss);%鎵惧嚭鏈?澶ч鐜囩殑鍒濆杩為浂浣嶇疆锛堝彲鑳藉瓨鍦ㄥ涓?傛墍浠ヤ笅闈㈣绔嬩簡寰幆锛?
        for z = 1:length(beginPosition)
            position = find(sj == beginPosition(z));
            ljTable = unique(lj(position));%鎵惧嚭鍚屼竴涓垵濮嬭繛闆朵綅缃笅瀵瑰簲鐨勮繛闆堕暱搴︼細姣斿锛屽彲鑳藉垵濮嬭繛闆朵綅缃兘鏄?6锛屼絾杩為浂闀垮害鍒嗗埆鏄?3,鍜?4锛屾墍浠ヤ篃瑕佸惊鐜?
            for i = 1: length(ljTable)
                ljFreq(i) = length(find(lj(position) == ljTable(i)));%缁熻杩為浂闀垮害鐨勯鐜?
            end
            t1(z) = max(ljTable(find( ljFreq == max(ljFreq)))); %缁熻鍚屼竴涓繛闆朵綅缃笅 鍑虹幇鏈?澶氱殑杩為浂闀垮害
%             Lj = ljTable'; Freq = ljFreq';
%             sjT =table(Lj,Freq);
        end
        startPosition = beginPosition(find(t1 == max(t1)));%Vij鐨勭j鍒楁槸鏈師鍏冪殑j-1娆℃柟锛屽洜姝ゅ噺1 
        t = max(t1);%杩斿洖鏈?澶ц繛闆跺垵濮嬩綅缃拰鏈?澶ц繛闆堕暱搴︼紝鍗宠繑鍥炵爜鐨勬渶澶ц繛闆跺垵濮嬩綅缃拰绾犻敊鑳藉姏
        if length(startPosition)==1%閬垮厤鍑虹幇澶氫釜璧风偣锛岃繖鏍疯绠楀嚭鐨刣etameasure鏄釜鍚戦噺锛屾病鍔炴硶鎵ц銆?=鐨勫垽鏂?
            theory = theoryZero(startPosition);
            measure = sjFreq(find(sjTable == startPosition));
            detameasure = abs(theory-measure);
            a =detameasure/theory*100;%鐩稿璇樊锛屾渶灏忕殑浣嶇疆涓轰及璁＄殑m
            rj = rankAlpha_i(startPosition);
            theorrandom = detath(startPosition)*M;
            b = abs(theorrandom-measure)/theorrandom*100;
%             th = detatheoryzero(startPosition);%闃堝?肩殑绠?鍗曡瀹?
%             c= abs(th-measure)/th*100;
            c = abs(2*theory-measure)/(theory*2)*100;
            d = (theory+detatheoryzero(startPosition)-measure)/(theory+detatheoryzero(startPosition))*100;
%             detath(i+1) = 0.5^rankAlpha_i(i+1);
%             detatheoryzero(i+1) = (0.5^rankAlpha_i(i+1))*(1-(1-tao)^ne)*M;
%             theoryzzero(i+1) = (1-tao)^ne *M ;
%             pt = theory/M;
%             pm = measure/M;
%             pth = th/M;
%             H = -pt*log2(pt) + pm*log2(pm);%鎵炬渶灏忕殑浣嶇疆鍗充负浼拌鐨刴
%             h = -pth*log2(pth) + pm*log2(pm);%鎵炬渶澶х殑浣嶇疆鍗充负浼拌鐨刴
%             detat = detath(startPosition);
%             ph = -detat*log2(detat) + pm*log2(pm);
%             E0 = (1 - detat)*M;
%             D0 = (1 - detat)*detat*M;
%             E1 = (1 - pt)*M;
%             D1 = (1 - pt)*pt*M;
%             aaa = D1-D0; bbb = D0*E1-D1*E0; ccc = D1*E0^2 - D0*E1^2 - 2*D0*D1*log(sqrt(D1/D0));
%             Threshold = (-bbb + sqrt(bbb^2-aaa*ccc))/aaa;
%             if a<=60 %a<=50||detameasure <= 2*th
%                 %detameasure/th%0.5*th <= detameasure && detameasure <= 1.5*th%measure<=1.1*theory && measure>= 0.9*theory%%
%                 flag = 1;%鏍囧織浣嶏紝涓?1浠ｈ〃me姝ｇ‘
%             end
        else        
            startPosition=-1;
            t=-1;  
            a=-1;theory=-1;measure=-1;rj=-1;b=-1;c=-1;d=-1;%th=-1;H=-1;h=-1;ph=-1;Threshold=-1;theorrandom=-1;detameasure=-1;
        end
else        
        startPosition=-1;
        t=-1;
        a=-1;theory=-1;measure=-1;rj=-1;b=-1;c=-1;d=-1;%th=-1;H=-1;h=-1;ph=-1;Threshold=-1;detameasure=-1;theorrandom=-1;
end    
 end

function T = gfConjugateroot(exp, m)%缁欏嚭浼界綏鍗庡煙骞傛寚鏁拌〃绀哄舰寮忥紝鎵惧嚭鍏辫江鏍瑰拰浠栦滑瀵瑰簲鐨勬渶灏忓椤瑰紡
%     exp = 0:2^m-2;%骞傛寚鏁?
    tp = gftuple(exp',m);%等效于tp = gftuple(exp',[1 0 1 1]);
    %楂樹綅鍦ㄥ悗 浼界綏鍗庡煙涓婂箓鎸囨暟鍒板悜閲忕殑杞崲
    str = fliplr(int2str(tp));%鐢变簬鍚戦噺楂樹綅鍦ㄥ悗锛屼负杞垚鍗佽繘鍒堕渶瑕佸厛缈昏浆鍚戦噺
    gfexp2bin = bin2dec(str);%杩斿洖鐩稿簲鐨勫崄杩涘埗
    rootgf = gf(gfexp2bin,m);%鍙樻垚浼界綏鍗庡煙涓婄殑鍏冪礌
    pl = minpol(rootgf);%姹傜浉搴旂殑鏈?灏忓椤瑰紡 楂樹綅鍦ㄥ墠
% 浠ヤ笅缁熻鍏锋湁鐩稿悓澶氶」寮忕殑骞傛寚鏁帮紝鍗虫壘鍒板叡杞牴锛屽苟鐩稿簲杈撳嚭鏈?灏忓椤瑰紡
    pl2str = int2str(double(pl.x));
    plsrt2dec = bin2dec(pl2str);
    plTable = unique(plsrt2dec);
    %寤虹珛瀛樺偍鍏辫江鏍瑰拰鐩稿簲鏈?灏忓椤瑰紡鐨勮〃鏍?
    T =table;
            for i = 1:length(plTable)
                Conjugate = (exp(find(plsrt2dec == plTable(i))))';
                if i==1
                    T.rootexp{i,1} = Conjugate; %鎯抽?愪釜寰?琛ㄦ牸閲屾斁鏁版嵁锛屾敞鎰忎娇鐢ㄥ皷鎷彿
                    T.minpoly{i,1} = plTable(i);
                    T.minpolyExp{i,1} = str2double(dec2bin(plTable(i)));
                else
                    T{i,:} = {Conjugate,plTable(i),str2double(dec2bin(plTable(i)))}; %鎯抽?愪釜寰?琛ㄦ牸閲屾斁鏁版嵁锛屾敞鎰忎娇鐢ㄥ皷鎷彿
                end
            end
end

function T = Table(exp,prim_poly)%缁欏嚭浼界綏鍗庡煙骞傛寚鏁拌〃绀哄舰寮忥紝鎵惧嚭鍏辫江鏍瑰拰浠栦滑瀵瑰簲鐨勬渶灏忓椤瑰紡
%     exp = 0:2^m-2;%骞傛寚鏁?
    tp = gftuple(exp',prim_poly);%prim_poly——低位在前，高位在后。楂樹綅鍦ㄥ悗 浼界綏鍗庡煙涓婂箓鎸囨暟鍒板悜閲忕殑杞崲
    str = fliplr(int2str(tp));%鐢变簬鍚戦噺楂樹綅鍦ㄥ悗锛屼负杞垚鍗佽繘鍒堕渶瑕佸厛缈昏浆鍚戦噺
    gfexp2bin = bin2dec(str);%杩斿洖鐩稿簲鐨勫崄杩涘埗
    T =table;
            for i = 1:length(exp)
                    T.powerSeries(i) = exp(i); %鎯抽?愪釜寰?琛ㄦ牸閲屾斁鏁版嵁锛屾敞鎰忎娇鐢ㄥ皷鎷彿
                    T.dec(i) = gfexp2bin(i);
            end
end

function [alpha_n,rankAlpha_i,theoryzzero,detatheoryzero,detath] = alpha_ij(me,M,vector,tao,channalChoice)
lc = length(vector);
ne = 2^me-1;
alpha = gf(2,log2(ne+1)); %alpha鏄浉搴旂殑鏈師澶氶」寮忕殑鏍?
alpha_n = zeros(lc,ne);
alpha_n=gf(alpha_n,me);
HbAlpha_i = zeros(me,ne);
rankAlpha_i = zeros(1,lc);
theoryzzero = zeros(1,lc);
detatheoryzero = zeros(1,lc);detath = zeros(1,lc);
%  pr = primpoly(3,'all');
     for i = 0:lc-1
        for j = 0:ne-1%姹俛lpha^ij,澶у皬鏄痭*n
            alpha_n(i+1,j+1) = alpha^(vector(i+1)*j);
        end
        %浠ヤ笅璁＄畻鏈?灏忔牎楠岀煩闃电殑绉?
        alpha_n_i = alpha_n.x(i+1,:);
        str = dec2bin(double(alpha_n_i),me);
        for ii=1:me
            for jj=1:ne
                HbAlpha_i(ii,jj) = str2double(str(jj,ii));
            end
        end
        rankAlpha_i(i+1) = gfrank(HbAlpha_i);
        if channalChoice ==1
            detath(i+1) = 0.5^rankAlpha_i(i+1);
            detatheoryzero(i+1) = (0.5^rankAlpha_i(i+1))*(1-(1-tao)^ne)*M;
            theoryzzero(i+1) = (1-tao)^ne *M ;
%             lk(i+1) = 0.5^rankAlpha_i(i+1)*M;
        end
     end
%      detatheoryzero = round(detatheoryzero);
%      theoryzzero = round(theoryzzero);
end

function [Vij,TheoryZero,Detatheoryzero] = GFFT1(me, M, msgRx,vector,tao, channalChoice)
lc = length(vector);
Vij = zeros(M,lc);
Vij=gf(Vij,me);
[alpha_n,TheoryZero,Detatheoryzero] = alpha_ij(me,M,vector,tao,channalChoice);
for i = 0:lc-1
    test1 = alpha_n(i+1,:); 
        for k = 1:M
            if channalChoice==1
                test2 = gf(msgRx.x(k,:),me);%double(msgRx.x(k,:))
            end
            if channalChoice==2
                test2 = gf(msgRx(k,:),me);%double(msgRx.x(k,:))
            end
            Vij(k,i+1) = test1 * test2';
        end
end
end

function [Vij,theoryzzero,detatheoryzero] = GFFT(me, M, msgRx, tao, channalChoice)% M-鐮佸瓧涓暟
%     global tao;
     ne=2^me-1;%ne浠ｈ〃姣忎釜鐮佸瓧鐨勯暱搴?
%     [~, alpha, ~]=gen_alpha(ne,me);
    alpha = gf(2,log2(ne+1)); %alpha鏄浉搴旂殑鏈師澶氶」寮忕殑鏍?
    rankAlpha_i = zeros(1,ne);
    theoryzzero = zeros(1,ne);
    detatheoryzero = zeros(1,ne);
    alpha_n = zeros(ne,ne);
    alpha_n=gf(alpha_n,me);
    Vij = zeros(M,ne);
    Vij=gf(Vij,me);
    HbAlpha_i = zeros(me,ne);
    for i = 0:ne-1
        for j = 0:ne-1%姹俛lpha^ij,澶у皬鏄痭*n
            alpha_n(i+1,j+1) = alpha^(i*j);
        end
        %浠ヤ笅璁＄畻鏈?灏忔牎楠岀煩闃电殑绉?
        alpha_n_i = alpha_n.x(i+1,:);
        str = dec2bin(double(alpha_n_i),me);
        for ii=1:me
            for jj=1:ne
                HbAlpha_i(ii,jj) = str2double(str(jj,ii));
            end
        end
        rankAlpha_i(i+1) = gfrank(HbAlpha_i);
        if channalChoice ==1
            detatheoryzero(i+1) = (0.5^rankAlpha_i(i+1))*(1-(1-tao)^ne)*M;
            theoryzzero(i+1) = (1-tao)^ne *M + detatheoryzero(i+1);
%             lk(i+1) = 0.5^rankAlpha_i(i+1)*M;
        end
        
        %杩欓噷琛ヤ笂AGWN淇￠亾涓嬫瘡鍒?0鍑虹幇鐨勬鐜?/涓暟PrAlpha_i
        %鏍规嵁GFFT鍏紡璁＄畻棰戣氨
        test1 = alpha_n(i+1,:); 
        for k = 1:M
            if channalChoice==1
                test2 = gf(msgRx.x(k,:),me);%double(msgRx.x(k,:))
            end
            if channalChoice==2
                test2 = gf(msgRx(k,:),me);%double(msgRx.x(k,:))
            end
            Vij(k,i+1) = test1 * test2';
        end
%         rankAlpha = rank(alpha_n);
        theoryzzero = round(theoryzzero);
        detatheoryzero = round(detatheoryzero);
    end
end
  
function [Vij,theoryzzero,detatheoryzero] = GFFTDepart(me, M, msgRx, columnvector, tao, channalChoice)% 璁＄畻鎸囧畾鍒楃殑浼界綏鍗庨璋辫繍绠?
%     global tao;
    ne = 2^me-1; %ne浠ｈ〃姣忎釜鐮佸瓧鐨勯暱搴?
%     [~, alpha, ~]=gen_alpha(ne,me);
    alpha = gf(2,log2(ne+1)); %alpha鏄浉搴旂殑鏈師澶氶」寮忕殑鏍?
    lc = length(columnvector);
    alpha_n = zeros(lc,ne);
    alpha_n=gf(alpha_n,me);
    Vij = zeros(M,lc);
    Vij=gf(Vij,me);
    rankAlpha_i = zeros(1,lc);
    HbAlpha_i = zeros(me,ne);
    theoryzzero = zeros(1,lc);
    detatheoryzero = zeros(1,lc);
    for i = 1:lc
        for j = 0:ne-1%姹俛lpha^ij,澶у皬鏄痭*n
            alpha_n(i,j+1) = alpha^(columnvector(i)*j);
        end
         %浠ヤ笅璁＄畻鏈?灏忔牎楠岀煩闃电殑绉?
        alpha_n_i = alpha_n.x(i,:);
        str = dec2bin(double(alpha_n_i),me);
        for ii=1:me
            for jj=1:ne
                HbAlpha_i(ii,jj) = str2double(str(jj,ii));
            end
        end
        rankAlpha_i(i) = gfrank(HbAlpha_i);
        if channalChoice ==1
             detatheoryzero(i) = (0.5^rankAlpha_i(i))*(1-(1-tao)^ne)*M;
            theoryzzero(i) = (1-tao)^ne *M + detatheoryzero(i);
%            theoryzzero(i) = ((1-tao)^ne + (0.5^rankAlpha_i(i))*(1-(1-tao)^ne))*M;%骞傛寚鏁板舰寮忔垚涓虹爜鏍圭殑姒傜巼鍏紡
        end
        %鏍规嵁GFFT鍏紡璁＄畻棰戣氨
        test1 = alpha_n(i,:); 
        for k = 1:M
            if channalChoice==1
                test2 = gf(msgRx.x(k,:),me);%double(msgRx.x(k,:))
            end
            if channalChoice==2
                test2 = gf(msgRx(k,:),me);%double(msgRx.x(k,:))
            end
            Vij(k,i) = test1 * test2';
        end
%         rankAlpha = rank(alpha_n);
    end
    theoryzzero = round(theoryzzero); %round-鍚戞渶杩戞暣鏁板彇鏁达紝鍥涜垗浜斿叆
    detatheoryzero = round(detatheoryzero);
end

function C = vectorPadding(A,B)%涓や釜涓嶅悓澶у皬鐨勮鍚戦噺鎷兼帴
    l=max([size(A,2),size(B,2)]);
    C=[padarray(A,[0 l-size(A,2)],'post');padarray(B,[0 l-size(B,2)],'post')];
    %B = padarray(A, padsize)( padsize涓涓?涓厓绱犱负濉厖鐨勮鏁帮紝绗簩涓厓绱犲～鍏呯殑鍒楁暟,post鏄～鍏呭湪鍏冪礌鍚庨潰
end

function C = tableCell2mat(T,colnum)%灏唗able涓殑cell鏁扮粍杞崲鎴愭暟鍊煎瀷鐭╅樀
    [row ~]=size(T);
        A=[];B=[];j=0;
        for i = 1: row
            conjugateroot = T{i,colnum};%鎯虫妸table鐨勭涓?鍒梒ell鏁拌浆鎴愭暟缁?
            B = cell2mat(conjugateroot)';
            t = B;
            B = A;
            A = t;%A瀛樺偍i+1娆¤绠楃殑鏁版嵁锛孊瀛榠娆¤绠楃殑鏁版嵁
            if i>1
                if j>0
                    B = C;
                end
                C = vectorPadding(B,A);
                j = j+1;
            end
        end
end

function Minpoly = switchminpoly(data,T1,T2)%鏌ヨ〃锛屾牴鎹產lpha寰楁渶灏忓椤瑰紡
[row,colum] = size(T1);finalminpoly=zeros(1,length(data));
    for i = 1:row
        for j = 1:colum
            for k=1:length(data)
                if data(k) == T1(i,j)
                    finalminpoly(k) = T2(i);
                end
            end
        end
    end
Minpoly = unique(finalminpoly);
end

function rt = genpolyroot(n,k)
%% 姹傜敓鎴愬椤瑰紡鐨勬牴
p = 2; 
genpoly = bchgenpoly(n,k);
f=fliplr(double(genpoly.x)); % Find roots of the polynomial.浣庝綅鍦ㄥ墠楂樹綅鍦ㄥ悗
[rt,~] = gfroots(f,log2(n+1),p);
rt = sort(rt);
end

function [testStat,thresh,params] = mmdTestGamma(X,Y,alpha,params)

    
m=size(X,1);



%Set kernel size to median distance between points IN AGGREGATE SAMPLE
if params.sig == -1
  Z = [X;Y];  %aggregate the sample
  size1=size(Z,1);
    if size1>100
      Zmed = Z(1:100,:);
      size1 = 100;
    else
      Zmed = Z;
    end
    G = sum((Zmed.*Zmed),2);
    Q = repmat(G,1,size1);
    R = repmat(G',size1,1);
    dists = Q + R - 2*Zmed*Zmed';
    dists = dists-tril(dists);
    dists=reshape(dists,size1^2,1);
    params.sig = sqrt(0.5*median(dists(dists>0)));  %rbf_dot has factor of two in kernel
end


%MMD statistic. Here we use biased 
%statistic and get Gamma fit.

K = rbf_dot(X,X,params.sig);
L = rbf_dot(Y,Y,params.sig);
KL = rbf_dot(X,Y,params.sig);


testStat = 1/m^2 * sum(sum(K + L - KL - KL'));
testStat = testStat * m; %null distirbution on m*MMD_b

%mean under H0 of MMD  
meanMMD  = 2/m * ( 1  - 1/m*sum(diag(KL))  );  

K = K - diag(diag(K));
L = L - diag(diag(L));
KL = KL - diag(diag(KL));
  
  
%Variance under H0 of MMD
varMMD = 2/m/(m-1) * 1/m/(m-1) * sum(sum( (K + L - KL - KL').^2 ));


al = meanMMD^2 / varMMD;
bet = varMMD*m / meanMMD;   

thresh = icdf('gam',1-alpha,al,bet);    %%%% TEST THRESHOLD

end

function [H]=rbf_dot(patterns1,patterns2,deg)

%Note : patterns are transposed for compatibility with C code.

size1=size(patterns1);
size2=size(patterns2);

%new vectorised version

G = sum((patterns1.*patterns1),2);
H = sum((patterns2.*patterns2),2);

Q = repmat(G,1,size2(1));
R = repmat(H',size1(1),1);

H = Q + R - 2*patterns1*patterns2';


H=exp(-H/2/deg^2);
end

 function [y]=generate_xinxi(n,seed)

    global G;
    global N;
    global K;

    rng(seed,'Twister');%鎸囧畾 rand銆乺andi 鍜? randn 浣跨敤鐨勯殢鏈烘暟鐢熸垚鍑芥暟鐨勭被鍨?,Mersenne Twister
    %rng(seed) 浣跨敤闈炶礋鏁存暟 seed 涓洪殢鏈烘暟鐢熸垚鍑芥暟鎻愪緵绉嶅瓙锛屼互浣? rand銆乺andi 鍜? randn 鐢熸垚鍙娴嬬殑鏁板瓧搴忓垪銆?
    xinxi=floor((N+1).*rand(n,K));
    Ram=zeros(n,N-K);

    for k=K:-1:1
        temp=add_2(Ram(:,N-K),xinxi(:,k));
        ram_shift=circshift(Ram,[0,1]);
        ram_shift(:,1)=0;
        Ram=add_2(mul_2(repmat(G,n,1),repmat(temp,1,N-K)),ram_shift);
    end
    y=[Ram,xinxi];
 end

function [reBchBitStream,xCode_noisyOut,BCHBitStream,pp]= bchEncode(n,k,nwords,SNR)
%% Initial
% 信源
msgTx = gf(randi([0 1],nwords,k));%Create a message.
                                  % randi()函数生成均匀分布的伪随机整数 大小为nwords*k
                                  %gf()是创建伽罗华域数组的函数
                                  %输出msgTx是一个变量，MATLAB将其识别为伽罗瓦域数组，而不是整数数组
% t = bchnumerr(n,k);%Find the error-correction capability.返回可纠错误的个数
%编码
[bchBitStream,~] = bchenc(msgTx,n,k);%enc = bchenc(msgTx,n,k);
%% 情况2：高斯加性白噪声信道+BPSK调制
    % BPSK调制
    xCode = zeros(nwords, n);
        for i=1:nwords
            for j=1:n
                xCode(i,j)=1-2*double(bchBitStream.x(i,j));%bchBitStream.x(i,j)返回unit32类型
            end
        end
    %加噪/信道方式1
%         sigma=(n/(k*2*(10^(0.1*SNR))))^(0.5);
%         xCode_noisyOut=normrnd(xCode,sigma.*ones(size(xCode)),nwords,n); 
    %加噪/信道方式2
    simu_SNR = 10*log10(2*10^(0.1*SNR));%https://blog.csdn.net/qq_41400572/article/details/93138804
    xCode_noisy = awgn(xCode,simu_SNR);%Gaus_noise_signal
    %解调
        x_bin_out2=zeros(nwords,n);
        x_bin_out2(logical(xCode_noisy<=0))=1; 
% bchBitStream = bchBitStream + randerr(nwords,n,1:t);%Corrupt up to t bits in each codeword.产生nwords*n的矩阵，每行有1~t个非零元素
%msgRx = bchdec(noisycode,n,k);%Decode the noisy code.
%check_mark=isequal(msgTx,msgRx);%Validate that the message was properly decoded.
%% 接收的比特流
[a,b] = size(x_bin_out2);%计算码流长度  numel用于统计矩阵元素个数
l=a*b;
reBchBitStream = reshape(x_bin_out2',1,l);%接收的BCH比特流(硬判决结果) reshape函数用于矩阵重组
xCode_noisyOut = reshape(xCode_noisy',1,l);%小数
BCHBitStream = reshape(bchBitStream.x',1,l);%发送信息
%比较解调数据和编码数据，有错误的位置标记在pp中
    pp=find(reBchBitStream~=BCHBitStream);
    [M1,q1] = biterr(reBchBitStream,BCHBitStream);%统计经过硬判决后的误码数目M1和误码率
    if isempty(pp)==1
        pp=0;
    end
%% 求生成多项式的根
% p = 2; 
% % primpolyStr = fliplr(dec2bin(primpoly(log2(n+1),'max'))); % A primitive polynomial for GF(2m) 低位在前高位在后
% % prim_poly = str2num(primpolyStr(:))';
% f=fliplr(double(genpoly.x)); % Find roots of the polynomial.低位在前高位在后
% [rt,~] = gfroots(f,log2(n+1),p);
% rt = sort(rt);
end

 function [msgGF,x_bin,realposition, t, msgRe,msgReGf,x_bin_out2, x_bin_out,positionError1] = rsEncode(n,k,nwords,prim,SNR,cc)
 %msgGF——发送信息的GF表示  
    msg = round(rand(nwords,k)*n);
    m=log2(n+1);%msg——发送的十进制信息 
    msgGF=gf(msg,m,prim);   
    if cc==1 
        [msgTx,realposition,t] = rsenc(msgGF,n,k);%msgTx——编码信息的GF表示
    end %realposition：连零初始位置,t：纠错能力
    if cc==2
        [msgTx,realposition,t]=rsenc(msgGF,n,k,'beginning');
    end
    [nwords, ~] = size(msg); n_symbol = n*nwords; n_bit = m*n_symbol;
    msgRe = zeros(nwords,n);
    msgT = msgTx.x;%msgT——编码信息的十进制表示%
    reRsBitStream = reshape(msgT',1,n_symbol);
    bin=dec2bin(reRsBitStream,m);
    x_bin = zeros(1,n_bit);
    
    for i=1:n_symbol
        for j=1:m
            x_bin((i-1)*m + j)=1-2*str2double(bin(i,j));%编码，0—1,1—-1
        end%x_bin——BPSK调制后信息
    end
    %加噪声方式1
%     sigma=(n/(k*2*(10^(0.1*SNR))))^(0.5);
%     x_bin_out=normrnd(x_bin,sigma.*ones(size(x_bin)),1,n_bit); %x_bin_out——加噪的接收二进制信息
    %r = normrnd(mu,sigma,sz1,...,szN) generates an array of normal random numbers, 
    %where sz1,...,szN indicates the size of each dimension.
    %加噪方式2
    simu_SNR = 10*log10(2*10^(0.1*SNR));%https://blog.csdn.net/qq_41400572/article/details/93138804
    x_bin_out = awgn(x_bin,simu_SNR);%Gaus_noise_signal
    %硬判决
    x_bin_out2=zeros(1,n_bit);%judge_signal
    x_bin_out2(logical(x_bin_out<=0))=1; %x_bin_out2——硬判决后接收信息的二进制表示
    %硬判决后对不可靠位进行翻转
    [sort_x_bin_out, I] = sort(abs(x_bin_out));%I为排序之后sort_x_bin_out中对应元素原来在x_bin_out中的下标
    %软判决（这种和硬判决得到的结果一样）
%     for k = 1:length(x_bin_out)
%         midVar = exp(2*x_bin_out(k)/sigma^2);
%         P0 = midVar/(1 + midVar);
%         P1 = 1/(1 + midVar);
%         if P0>P1
%             x_bin_out1(k) = 0;
%         else
%             x_bin_out1(k) = 1;
%         end
%     end
%     AA = find(x_bin_out1'~=x_bin_out1');
        for i=1:nwords
            for j = 1:n
                numSymbol = n*(i-1)+j;
                %硬判决
                x2=x_bin_out2(m*(numSymbol-1)+1:m*numSymbol); 
                msgRe(i,j)=bin2dec(num2str(x2));%msgRe——硬判决后接收信息的十进制表示
%                 %软判决
%                 x1=x_bin_out1(m*(numSymbol-1)+1:m*numSymbol); 
%                 msgRe1(i,j)=bin2dec(num2str(x1));
            end
        end
        msgReGf=gf(msgRe,m,prim); %msgReGf——硬判决后接收信息的GF表示
    positionError = find(msgRe'~=msgT');
%     positionError1 = find(msgRe1'~=msgT');
    x_bin(x_bin==1)=0;
    x_bin(x_bin==-1)=1;
    positionError1 = find(x_bin~=x_bin_out2);
    [M1,q1] = biterr(x_bin,x_bin_out2);%统计经过硬判决后的误码数目M1和误码率
    %% 查看符号错误和比特错误个数是否相等 1——每个符号内发生一个错误的概率大，即发生多个错误的概率是小概率
    N1 = ceil(positionError./n);%符号级错误个数
    N2 = ceil(positionError1./(m*n));%比特级错误个数  N1和N2近似，说明如果有错，则每个符号里一般只发生一个错误
    EbN0 = 10.^(SNR/10);%分贝变成数值形式
    BER = 1/2.*erfc(sqrt(EbN0));
    Pe = BER; 
    Group_inter = ceil(1/Pe);%平均多长的比特出现一个错误
    Group = ceil(length(x_bin)/Group_inter);
    N3 = ceil(positionError1./Group_inter);
    voltage = zeros(1,Group);%记录每组中的最小电平值，该值代表可靠度
    pos = zeros(1,Group);%记录每组中的最小电平值位置
    for g = 1:Group
        if Group_inter*g < length(x_bin)
            [voltage(g),p] = min(abs(x_bin_out(Group_inter*(g-1)+1:Group_inter*g)));
        else
            [voltage(g),p] = min(abs(x_bin_out(Group_inter*(g-1)+1:end)));
        end
        pos(g) = Group_inter*(g-1)+p;
        if x_bin_out2(pos(g))==1
            x_bin_out2(pos(g)) = 0;
        else
            x_bin_out2(pos(g)) = 1;
        end
    end
    [~,I] = sort(voltage);
    pos_sorted = pos(I);
    poss = pos_sorted(1:3);
    success = intersect(positionError1,poss);%找两个向量里相同的元素
    positionError_modify = find(x_bin~=x_bin_out2);
 end
 
function [Vij] = GFFT_RS(me,msgRx,vector,prim,flag)
[row,~] = size(msgRx);
lc = length(vector);
Vij = zeros(row,lc);
Vij=gf(Vij,me,prim);
alpha = gf(2,me,prim); %alpha鏄浉搴旂殑鏈師澶氶」寮忕殑鏍?
ne = 2^me-1;
alpha_n = zeros(lc,ne);
alpha_n=gf(alpha_n,me,prim);
alpha_n1=gf(alpha_n,me,prim);

if flag==1
    for i = 0:lc-1
        for j = ne-1:-1:0%姹俛lpha^ij,澶у皬鏄痭*n
            alpha_n(i+1,ne-j) = alpha^(vector(i+1)*j );%闄嶅簭
        end
    end

    for i = 0:lc-1
        test1 = alpha_n(i+1,:); 
            for k = 1:row
                test2 = gf(msgRx(k,:),me,prim);%double(msgRx.x(k,:))
                Vij(k,i+1) = test1 * test2';%接收到的信息是高位在前
            end
    end 
end

if flag==2
    for i = 0:lc-1
        for j = 0: ne-1%姹俛lpha^ij,澶у皬鏄痭*n
            alpha_n1(i+1,j+1) = alpha^(vector(i+1)*j);
        end
    end
    for i = 0:lc-1
        test1 = alpha_n1(i+1,:); 
            for k = 1:row
                test2 = gf(msgRx(k,:),me,prim);%double(msgRx.x(k,:))
                Vij(k,i+1) = test1 * test2';
            end
    end 
end 
end

function [Vij] = GFFT_BCH(me,msgRx,vector,flag)
[row,~] = size(msgRx);
    ne=2^me-1;
    alpha = gf(2,log2(ne+1)); 
    alpha_n = zeros(ne,ne);
    alpha_n = gf(alpha_n,me);
    alpha_n1 = gf(alpha_n,me);
    Vij = zeros(row,ne);
    Vij=gf(Vij,me);
    
if flag == 1
    for i = 0:ne-1
        for j = ne-1:-1:0
            alpha_n(i+1,ne-j) = alpha^(vector(i+1)*j );
        end
        test1 = alpha_n(i+1,:); 
        for k = 1:row
            test2 = gf(msgRx(k,:),me);
            Vij(k,i+1) = test1 * test2';
        end
    end
end
if flag == 2
    for i = 0:ne-1
        for j = 0:ne-1
            alpha_n1(i+1,j+1) = alpha^(i*j);
        end
        test1 = alpha_n1(i+1,:); 
        for k = 1:row
            test2 = gf(msgRx(k,:),me);
            Vij(k,i+1) = test1 * test2';
        end
    end
end
end

function [numZeros,AcorrectCode] = findZeros(Data,column)%鎵惧嚭鐭╅樀Data閲屾寚瀹氬垪column涓殑鍏叡闆跺潡鐨勯暱搴?
l = length(column);commonZerosPosition=[];
for i =1:l
    positionZeros = find(Data(:,column(i))==0);%鎵炬瘡涓?鍒椾腑0鐨勪綅缃?
    if i == 1
        a1 = positionZeros;
        a2 = intersect(positionZeros(:),a1(:));
        %瀵绘壘涓や釜鐭╅樀涓叡鍚屽厓绱犵殑鍛戒护锛熷搴斾綅缃浉鍚岀敤A(A==B)锛屼綅缃笉鑰冭檻鐢╥ntersect(A(:),B(:))
        %濡俛=[1:5],b=[1:2:10];鍒檌ntersect(a1(:),a2(:))=[1 2 3]'
    else
        commonZerosPosition = intersect(positionZeros(:),a2(:));
        %杩斿洖涓ゅ垪閮藉惈0鐨勫叡鍚屼綅缃?
    end
end
numZeros = length(commonZerosPosition);%杩斿洖鎸囧畾鍒楅兘鍚?0鐨勪釜鏁?
if ~isempty(commonZerosPosition)
    AcorrectCode = commonZerosPosition;
else
    AcorrectCode = [];
end
end


function DecOutput = gf2dec(GFInput,m,prim_poly)
GFInput = GFInput(:)';% force a row vector
GFRefArray = gf([0:(2^m)-1],m,prim_poly);
for i=1:length(GFInput)
    for k=0:(2^m)-1
        temp = isequal(GFInput(i),GFRefArray(k+1));
        if (temp==1)
            DecOutput(i) = k;
        end
    end
end
end

function [me,y,msgReRadomStream] = initialIdentify_m(n,k,nwords,primChoose,begRadom,SNR)
% m=log2(n+1);
%% 产生信息
% for aa=1:2
msg = round(rand(nwords,k)*n);
% end
[~,~,~,~, msgRe, msgRebin,x_bin_out,aaa] = rsEncode(n,k,msg,primChoose,SNR,1);%msgTx鏍煎紡涓轰冀缃楀崕鍩?
% [row, col] = size(msgRe); l = row * col;
% msgReStream = reshape(msgRe',1,l)
msgReRadomStream = msgRebin(begRadom:end);%随机截取
Rel = length(msgReRadomStream);
msgRxRank=zeros(); %aaa=zeros();
% exp = 0:n-1;
% T = fsetforBchIdent.Table(exp,[1 1 0 1]);
flag = 1;
for me = 3:8
    ne = 2^me-1;
    for beg = 1:ne*me
        M = floor((Rel-beg+1)/(ne*me));
        msgRxReconstrct = reshape(msgReRadomStream(beg:beg+(ne*M)*me-1),[ne*me,M])';
        % 转成symbol求秩
%         for kk = 1:ne*M
%             msgRxReconstrctzhuanzhi = msgRxReconstrct';
%             aa(kk,:)= int2str(msgRxReconstrctzhuanzhi(me*(kk-1)+1:me*kk));
%             bb(kk)=bin2dec(aa(kk,:));
%         end
%         msgRe = reshape(bb,ne,M)';
%         msgRerank = rank(msgRe);
        % 用bit求秩
        [row, col] = size(msgRxReconstrct);
        if row<col
            flag = 0;
            break;
        end
        gfmsgRx = gf(msgRxReconstrct,me);
        msgRxRank(me-2,beg) = rank(gfmsgRx);
%         prim = primpoly(me,'all');
%         gfmsgRxx = gf(msgRxReconstrct,me,prim(2));
%         msgRxRankk(me-2,beg) = rank(gfmsgRxx);
%         a = isequal(msgRxRank,msgRxRankk);%%求秩需要用bit求，且结果和p(x)无关
%         %转换成伽罗华域的元素
%         msgRxReconstrct = reshape(msgReRadomStream(beg:beg+(ne*M)*me-1),[me,ne*M])';
%         for i = 1:ne*M
%             aa = num2str(msgRxReconstrct(i,:));
%             msgRxDec(i) = bin2dec(aa);
%         end
%         msgRxDec = reshape(msgRxDec,[ne,M])';
%         aaa = rank(msgRxDec);
    end
    if flag == 1 && max(msgRxRank(me-2,:)) - min(msgRxRank(me-2,:)) ~= 0%或者用秩小于列数来判断
        [~,y] = find(msgRxRank(me-2,:) == min(msgRxRank(me-2,:)));
        break;
    elseif flag == 0
        y = 0;%y=0表示没能正确识别
        break;
    end
%     if flag == 0
%         y = 0;%y=0表示没能正确识别
%         break;
%     else
%         if max(msgRxRank(me-2,:)) - min(msgRxRank(me-2,:)) ~= 0
%             [~,y] = find(msgRxRank(me-2,:) == min(msgRxRank(me-2,:)));
%             break;
%         else
%             y = -1;%y=-1表示
%         end
%     end
end
end

function [me,y,inde,msgReRadomStream,n_suceess,snNum,snyNum,T] = dichotomyIdentify_m(n,k,nwords,primChoose,CodeChoice,begRadom,SNR)
m = log2(n+1);
snNum = 0; snyNum = 0;inde = 1;n_suceess=zeros(1,5);
msg = round(rand(nwords,k)*n);
if CodeChoice == 1
    [~,~,~,~, msgRe,~, msgRebin,x_bin_out,pp] = rsEncode(n,k,msg,primChoose,SNR,1);%msgTx鏍煎紡涓轰冀缃楀崕鍩?
elseif CodeChoice == 2
    [msgRebin,x_bin_out,BCHBitStream,pp]= bchEncode(n,k,nwords,SNR);
end
%信息截取
msgReRadomStream = msgRebin(begRadom:end);%随机截取对应的硬判决后的信息
% x_binRadomStream = x_bin(begRadom:end);%随机截取对应的原发送信息
Rel = length(msgReRadomStream);
x_bin_out = x_bin_out(begRadom:end);%随机截取
abs_x_bin_out = abs(x_bin_out);
%可靠度排序
reliablity = zeros(1,Rel);
EbN0 = 10.^(SNR/10);%分贝变成数值形式
BER = 1/2.*erfc(sqrt(EbN0));
Pe = BER; 
% if CodeChoice == 1
%     Pe = BER*m; 
% elseif CodeChoice == 2
%     Pe = BER; 
% end
BEN = ceil(Pe * length(msgRebin));%BEN表示比特误码个数
% semilogy(SNR,BER);%坐标轴可非均匀显示
[A, ~] = sort(abs_x_bin_out);
th = A(BEN);% th1 = A(length(aaa));
for l = 1:Rel
    if abs_x_bin_out(l)> 3*th
        reliablity(l) = 1;
    elseif abs_x_bin_out(l) > 2*th && abs_x_bin_out(l) <= 3*th
        reliablity(l) = 2;
    else
        reliablity(l) = 3;
    end
end
msgRxRank=zeros();%msgRxRank1=zeros();
%% 识别m
for me = 3:8
    if me>m
        y = 0;
        break;
    end
    ne = 2^me-1;
    %编码选择
    if CodeChoice ==1 %选择RS编码
        mn = me * ne;
    elseif CodeChoice == 2
        mn = ne;
    end
    %研究随机矩阵的秩特性，推出阈值
    Ps = zeros(1,5);
    for s = 0:5
        Ps(s+1) = RankRandomBinMat(s,mn);
    end
    P = 0.0052286;%+0.12835;%P 1-Ps(1)-Ps(2)-Ps(3)= Ps(4)
    mean = P*mn; sigma2 = P*mn*(1-P);sigma = sqrt(sigma2);
    th_m = mean + 6 * sigma;%把多次试验看成正态分布，利用3sigma原则设置阈值，参考文献
    %《Novel Blind Interleaver Parameter Estimation in a Noncooperative Context》
    T =table;
    %测试不同初始位置产生的秩情况
    for beg = 1:mn
        [msgRxrank, ~,~,id] = FindRank(msgReRadomStream,reliablity,Rel,beg,pp,me,x_bin_out,CodeChoice);
        msgRxRank(me-2,beg) = msgRxrank;
                   T.N(beg) = beg;
                   T.ID{beg,:} = {id};
        if flag == 0
            y = 0;%表示数据不够，需要增加接收码字的长度
            break;%flag=0表示数据不够，需要增加接收码字的长度
        end
    end
    %% 判断正误
    r_m = msgRxRank(me-2,:);
    r_m(r_m==0)  = inf;%仿真发现有秩等于0的情况（零矩阵的秩为0）
    n_suceess(me-2) = length(find(r_m <= mn - 3));%计算秩小于mn-2的个数，即成功个数
        %如果秩小于mn - 3大于随机矩阵理论上的个数，说明此时的m准确
        if n_suceess(me-2) >= floor(th_m) || min(r_m)<=mn-4%或者用秩小于列数来判断       
            if me == m
                %找最小秩对应的位置，其非常有可能是初试位置
                [~,y] = find(r_m == min(r_m));
            else
                y=-1;
                break;
            end
                %当最小秩不只是一个时，找最小的码重分布所在的位置，其理论上应该为真实位置
                if length(y) ~=1
                    TmsgRxReconstrct = table;
                    snNum = snNum + 1;
                    codeWeightDis = zeros(length(y),1);codeWeightDis1 = zeros(length(y),1);
                    for i = 1:length(y)
                        [~, msgRxReconstrct,weightMartix,id] = FindRank(msgReRadomStream,reliablity,Rel,y(i),pp,me,x_bin_out,CodeChoice);
                        TmsgRxReconstrct.i(i) = i;
                        TmsgRxReconstrct.msgRxReconstrct{i,:} = {msgRxReconstrct};
                        TmsgRxReconstrct.ID{i,:} = {id};
                        [ro, ~] = size(weightMartix);
                        codeWeight = sum(weightMartix==1,2);
                        codeWeightNum = histc(codeWeight,unique(codeWeight));%统计码重的个数
                        P_ro = codeWeightNum/ro;
                        codeWeightDis(i) = (mn+1)/(mn)*sum((P_ro - 1/(mn+1)).^2);
                        P_ro1=zeros(mn+1,1);
                        P_ro1(unique(codeWeight)+1) = codeWeightNum/ro;
                        codeWeightDis1(i) = (1+1/mn)*sum((P_ro1 - 1/(mn+1)).^2);
                        codeWeightDis2(i) = sum(-P_ro.*log(P_ro));
                    end
                    inde = find(codeWeightDis2 == min(codeWeightDis2));
                    frameHeader = mn-y(inde)+2;
                    if frameHeader>mn
                        frameHeader = frameHeader - mn;
                    end
                    if begRadom == frameHeader
                        snyNum = snyNum + 1;
                    end
                end
            break;
%         elseif 
%             if me == m
%                 %找最小秩对应的位置，其非常有可能是初试位置
%                 [~,y] = find(msgRxRank(me-2,:) == min(msgRxRank(me-2,:)));
%                 break;
%             end
        end
end
end

function [BER,nwordsNeeded] = SNRtoBER(n,SNR,CodeChoice)
%CodeChoice = 2;%1-RS,2-BCH
%Input——SNR
%Output——BER误码率，nwordsNeeded-要想完成识别需要的最少码字
EbN0 = 10.^(SNR/10);%分贝变成数值形式
m=log2(n+1);
BER = zeros(1,length(SNR));nwordsNeeded = zeros(1,length(SNR));
for i=1:length(SNR)
BER(i) = 1/2.*erfc(sqrt(EbN0(i)));
    if CodeChoice==1
        nwordsNeeded(i) = ceil(m/(1-BER(i))^(n*m));
    elseif CodeChoice==2%BCH
        nwordsNeeded(i) = ceil(1/(1-BER(i))^n);
    end
end
% figure (1);
% plot(SNR,BER); 
% set(gca,'yscale','log');
% figure (2);
% plot(SNR,nwordsNeeded);
% set(gca,'yscale','log');
end

function [x_binMsg,msgReHardDecision,x_bin_With_noise,reliablity,pp,realposition, realt,th] = msgIntercepted(n,k,nwords,primChoose,SNR,CodeChoice,begRadom)
%Input-begRadom:截取的第一位是从哪开始的
%Output-x_binMsg：截取到的码流对应的真实发送信息，这个在实际中是未知的，只是便于鉴别选的码字是不是可靠
%Output-msgReHardDecision：随机截取对应的硬判决后的信息
%Output-x_bin_out：随机截取对应的电平信息
%Output-reliablity：每个bit的可靠度；pp-错误位置；realposition-连零起始位置, realt-连零长度
%Step1：产生信息
if CodeChoice == 1%RS
    [~,x_bin,realposition, realt, ~,~, msgRebin,x_bin_out,pp] = rsEncode(n,k,nwords,primChoose,SNR,1);
    %x_bin编码后的二进制信息，msgRebin硬判决信息，x_bin_out1电平信息，pp错误位置
elseif CodeChoice == 2%BCH
    [msgRebin,x_bin_out,x_bin,pp]= bchEncode(n,k,nwords,SNR);%pp是原发送信息的错误位置
    realt = bchnumerr(n,k);
    realposition = 1;
end
pp = pp-begRadom+1;%根据截取的位置更新错误位置
%Step2：信息截取
x_binMsg = x_bin(begRadom:end);%随机截取对应的原发送信息
msgReHardDecision = msgRebin(begRadom:end);%随机截取对应的硬判决后的信息
x_bin_With_noise = x_bin_out(begRadom:end);%随机截取对应的电平信息
Rel = length(msgReHardDecision);
abs_x_bin_out = abs(x_bin_With_noise);
%Step3：每个bit可靠度排序
EbN0 = 10.^(SNR/10);%分贝变成数值形式
BER = 1/2.*erfc(sqrt(EbN0));
Pe = BER; 
BEN = ceil(Pe * length(msgRebin));%BEN表示比特误码个数
% semilogy(SNR,BER);%坐标轴可非均匀显示
[A, ~] = sort(abs_x_bin_out);
th = A(BEN);% th1 = A(length(aaa));
reliablity = zeros(1,Rel);
    for l = 1:Rel%每个bit分配可靠度
        if abs_x_bin_out(l)> 3*th
            reliablity(l) = 1;
        elseif abs_x_bin_out(l) > 2*th && abs_x_bin_out(l) <= 3*th
            reliablity(l) = 2;
        else
            reliablity(l) = 3;
        end
    end
end

function [T1,msgRxHardDecisionReconstrct,d,a,b,c,e] = FindGoodCode(x_binMsg,msgReHardDecision,x_bin_With_noise,reliablity,pp,beg,me,mne,BENperCodeword,CodeChoice,BER)
%Input-beg为估计的开始位置
%Output-选出好码的id
%Step4：根据遍历的位置beg和遍历的m进行码字的可靠度排序
Rel = length(msgReHardDecision);
M = floor((Rel-beg+1)/mne);
sumReliability = zeros(1,M);
Nchoose = ceil(M*(1-BER)^mne/3);
T1 =table;
%% Criterion 1:
        msgRxHardDecisionReconstrct = reshape(msgReHardDecision(beg:beg+mne*M-1),[mne,M])';
        x_bin_With_noise_Reconstrct = reshape(x_bin_With_noise(beg:beg+mne*M-1),[mne,M])';
        reliablityReconstrct = reshape(reliablity(beg:beg+mne*M-1),[mne,M])';
        for i=1:M%码字所有电平都满足阈值条件，称为好码，记为第一类
            sumReliability(i) = sum(reliablityReconstrct(i,:));
        end
        [reliabilitySort, index] = sort(sumReliability(1:i));%根据可靠度排序
        id1 = index(find(reliabilitySort==mne));
%         category = histc(reliabilitySort,unique(reliabilitySort));
        if length(id1) < Nchoose %至少有两个满足电平条件的码字，才能填个循环移位组成个长条矩阵，因为1个码字最多只能构成一个方阵
            id1 = index(1:Nchoose);
        end
%% Criterion 2:
        P = zeros(1,M);
        if CodeChoice == 1%RS
            ne = 2^me-1;
            reliable_n = zeros(M,ne);
            for ii = 1:M
                for jj = 1:ne
                    [valtage,~] = min(abs(x_bin_With_noise_Reconstrct(ii,me*(jj-1)+1:jj*me)));%每个symbol的可靠度用最小电平值代替
                    reliable_n(ii,jj) = valtage;
                end
                sort_reliable_n = sort(reliable_n(ii,:));
                P(ii) = sum(sort_reliable_n(1:ceil(BENperCodeword)));%电平值代表可靠度
            end
        end
        if CodeChoice == 2%BCH
            for ii = 1:M
                [~,pos] = sort(abs(x_bin_With_noise_Reconstrct(ii,:)));
                P(ii) = sum(abs(x_bin_With_noise_Reconstrct(ii,pos(1:ceil(BENperCodeword)))));%电平值代表可靠度
            end
        end
        [~,I] = sort(P,'descend');%简化的MA模块%将数据从大到小排列,'descend'
        truePosition = setdiff(1:M,ceil(((pp-beg+2-1)./mne)));%真实错误位置
%% 尝试各种方式选择好码
        id = [];
        for kkk = 1:Nchoose
           if ~isempty (intersect(I(kkk), id1))
               id = [id, I(kkk)];%id取I1:Nchoose)和id1的交集
           end
        end
        if length(id) <=1
            id  = [];
        end
        j3 = length(intersect(id,truePosition));
        a = j3/length(id);%选出的id里面的准确度
        T1.ID{1,:} ={id};%T1的第一行代表可信度最高的码字编号，称为第一种可靠度
        I1 = I(1:Nchoose);%T1存储的是第二种判别方式找到的码字2022.10.16
        dd = union(id,I1,'stable');
        T1.ID{2,:} = {setdiff(I1,id,'stable')};%第二行代表利用最小电平判定的可靠度，称为第二种可靠度
        T1.ID{3,:} = {setdiff(id1,id,'stable')};%'stable'以原顺序返回，
        T1.ID{4,:} = {dd};%'stable'以原顺序返回，union(id,I1,'stable')
        b = length(intersect(id1,truePosition))/length(id1);
        c = length(intersect(I1,truePosition))/length(I1);
        d = length(intersect(dd,truePosition))/length(dd);
        
        isequal(c,d)
        ID = intersect(id1,I1,'stable');
        e = length(intersect(ID,truePosition))/length(ID);
        %第三行代表利用比特位可靠度叠加判定的可靠度，称为第三种可靠度
end

function msgRxRank = solveRank(id,msgRxHardDecisionReconstrct,me,mne)
        %如果满足电平条件的数目不足，就根据其循环移位特性把现有的数据循环扩充
        if length(id) < mne%码字数目不够，循环来凑
            msgRxHardReconstrct = msgRxHardDecisionReconstrct(id,:);
            msgRxHardReconstrct = unique(msgRxHardReconstrct,'rows','stable');%删除相同的行,并按原顺序排列
            msgRxHardReconstrct(all(msgRxHardReconstrct==0,2),:)=[];%删除全零行
            msgRxHardReconstrct(all(msgRxHardReconstrct==1,2),:)=[];%删除全1行
            [ro, col] = size(msgRxHardReconstrct);
            msgRxCircle = zeros(2*mne,col);%主要是开辟一个较长的竖条矩阵
            for j = 1:col
                msgRxCircle(ro*(j-1)+1:ro*j,:)=circshift(msgRxHardReconstrct,[0,me*(j-1)]);
                if ro*j >= mne
                    break;
                end
            end %gallery('circul',h)可实现对向量h的循环移位
            msgRx = msgRxCircle(1:mne,:);
        elseif length(id) >= mne
            msgRx = msgRxHardDecisionReconstrct(id(1:mne),:);
        end
        gfmsgRx = gf(msgRx,me);
        msgRxRank = rank(gfmsgRx);  
end
function [y,index,snNum] = analyseRank(r_m,me,mne,msgReHardDecision)
%Input-r_m在估计me下，通过遍历不同位置求得的秩
%Output-y最小秩位置，index最小秩不唯一的时候，通过权重分布选出一个
%Output-snNum代表最小秩不唯一的次数，snyNum代表能通过权重分布找出来准确位置的次数，则snNum/snyNum代表挑选的准确度
%研究随机矩阵的秩特性，推出阈值
    Ps = zeros(1,5); y = 0;index = 1;snNum = 0;
    for s = 0:5
        Ps(s+1) = RankRandomBinMat(s,mne);
    end
    P = 0.0052286;%+0.12835;%P 1-Ps(1)-Ps(2)-Ps(3)= Ps(4)
    mean = P*mne; sigma2 = P*mne*(1-P);sigma = sqrt(sigma2);
    th_m = mean + 6 * sigma;%把多次试验看成正态分布，利用3sigma原则设置阈值，参考文献
    %《Novel Blind Interleaver Parameter Estimation in a Noncooperative Context》
%% 判断me正误
    r_m(r_m==0)  = inf;%仿真发现有秩等于0的情况（零矩阵的秩为0）
    n_suceess(me-2) = length(find(r_m <= mne - 3));%计算秩小于mn-2的个数，即成功个数
    %注意：当SNR大且码率小时，记得把上面的条件改为小于号。因为这种情况下很可能发生秩缺而提前终止算法
        %如果秩小于mn - 3大于随机矩阵理论上的个数，说明此时的m准确
        if n_suceess(me-2) >= ceil(th_m) || min(r_m)<mne-4%或者用秩小于列数来判断       
            [~,y] = find(r_m == min(r_m));%找最小秩对应的位置，其非常有可能是初试位置
            %当最小秩不只是一个时，找最小的码重分布所在的位置，其理论上应该为真实位置
            if length(y) ~=1
                snNum = 1;
                index = weightAnalyse(y,mne,msgReHardDecision);
            end
        end
end

function inde = weightAnalyse(y,mne,msgReHardDecision)%输入的y是一个向量，其代表最小秩不唯一情况时的，最小秩的不同位置
codeWeightDis = zeros(length(y),1);codeWeightDis2 = zeros(length(y),1);
Rel = length(msgReHardDecision);
for i = 1:length(y)
    M = floor((Rel-y(i)+1)/mne);
    weightMartix = reshape(msgReHardDecision(y(i):y(i)+mne*M-1),[mne,M])';
    [ro, ~] = size(weightMartix);
    codeWeight = sum(weightMartix==1,2);
    codeWeightNum = histc(codeWeight,unique(codeWeight));%统计码重的个数
    P_ro = codeWeightNum/ro;
    codeWeightDis(i) = (mne+1)/(mne)*sum((P_ro - 1/(mne+1)).^2);
%     P_ro1=zeros(mn+1,1);
%     P_ro1(unique(codeWeight)+1) = codeWeightNum/ro;
%     codeWeightDis1(i) = (1+1/mn)*sum((P_ro1 - 1/(mn+1)).^2);
    codeWeightDis2(i) = sum(-P_ro.*log(P_ro));
end
inde = find(codeWeightDis2 == min(codeWeightDis2));
end

function msgRe = findmsgReReshapeForGFFT(ne,mne,msgReHardDecision,position,id_for_GFFT,CodeChoice)
me = log2(ne+1);
Rel = length(msgReHardDecision);
M = floor((Rel-position+1)/mne);
msgRxHardDecisionReconstrct = reshape(msgReHardDecision(position:position+mne*M-1),[mne,M])';
msgReReshapeForGFFTChooice = msgRxHardDecisionReconstrct(id_for_GFFT,:);%取出指定id下的码字
msgReReshapeForGFFTChooice = unique(msgReReshapeForGFFTChooice,'rows','stable');%删除相同的行,并按原顺序排列
msgReReshapeForGFFTChooice(all(msgReReshapeForGFFTChooice==0,2),:)=[];%删除全零行
msgReReshapeForGFFTChooice(all(msgReReshapeForGFFTChooice==1,2),:)=[];%删除全1行 
[row, col] = size(msgReReshapeForGFFTChooice);
msgRe = zeros(length(id_for_GFFT),ne);
     if CodeChoice == 1
        for i=1:row
            for j = 1:ne
                x2=msgReReshapeForGFFTChooice(i,(j-1)*me+1:j*me); 
                msgRe(i,j)=bin2dec(num2str(x2));%msgRe——硬判决后接收信息的十进制表示
            end
        end
     else
         msgRe = msgReReshapeForGFFTChooice;
     end
end

function [PrimPolyIdentify,genpolynomial,spx,sgx]= RsIdent_px(m,msgRe,CodeChoice,realposition, realt,primChoose) 
%Input:
%Output:
n = 2^m-1;
vector = 0:n-1;
prim = primpoly(m,'all');
l = length(prim);
    spx = 0;    sgx = 0; genpolynomial = 0; PrimPolyIdentify = 0;
        for i = 1:l
            if CodeChoice == 1
                Vij0 = GFFT_RS(m,msgRe,vector,prim(i),1);
            elseif CodeChoice == 2
                Vij0 = GFFT_BCH(m,msgRe,vector,1);
            end
            Vij0duble = double(Vij0.x);
            [startPosition,t] = zeroIdent(Vij0duble(1:end,2:end));%鍒犲幓棰戣氨绗竴鍒?
            if ~isempty(t) && length(startPosition)==1
                [measureZeros,AcorrectCode] = findZeros(Vij0duble(1:end,2:end),startPosition:startPosition+t-1);
                if t>=2 && mod(t,2)==0 
                    if CodeChoice == 1
                        alpha = gf(2,m,prim(i)); 
                        genpoly = 1;
                        for j=mod(startPosition + (0:t-1), n)
                            evalc('genpoly = conv(genpoly,[1 alpha.^(j)]);');
                        end
                        genpolynomial = genpoly.x;
                        k_hat = n - (length(genpoly.x) - 1);
                        msgTest = msgRe(AcorrectCode(1),1:k_hat);
                        msgGF1=gf(msgTest,m,prim(i));
                        aaa = rsenc(msgGF1,n,k_hat);
                    elseif CodeChoice == 2
                        T = bchnumerr(n);%Calculate the possible message length combinations for a BCH code word length of n.
                        [row, ~] = size(T);
                        row1 = mod(find(T == t/2),row);%t/2是真正的纠错能力，这里t代表的连零长度
                        if row1 == 0
                            row1 = row;
                        end
                        k_hat = T(row1, 2);
                        msgTest = msgRe(AcorrectCode(1),1:k_hat);
                        msgGF1=gf(msgTest);
                        [aaa,genpoly] = bchenc(msgGF1,n,k_hat); %BCH的生成多项式
                        genpolynomial = genpoly.x;
                    end
                    if aaa == msgRe(AcorrectCode(1),:)
                        break;
                    end
                end
            end
        end
        if ~isempty(startPosition)
            if max(startPosition) == realposition && t == 2*realt%startPosition可能有多个
                sgx = sgx + 1;
            end
            PrimPolyIdentify = prim(i);
            if PrimPolyIdentify == primChoose
                spx = spx + 1;
            end  
        end
end

function [msgRxRank, msgRxReconstrct,weightMartix,id] = FindRank(msgReRadomStream,reliablity,Rel,beg,pp,me,x_bin_out,CodeChoice)%根据收到的码流，从不同位置截取求秩
ne = 2^me-1;
if CodeChoice ==1 %选择RS编码
    mne = me * ne;
elseif CodeChoice == 2
    mne = ne;
end
M = floor((Rel-beg+1)/mne);
flag1 = zeros(1,M);sumReliability = zeros(1,M);
        msgRxReconstrct = reshape(msgReRadomStream(beg:beg+mne*M-1),[mne,M])';
        x_binReconstrct = reshape(x_bin_out(beg:beg+mne*M-1),[mne,M])';
        reliablityReconstrct = reshape(reliablity(beg:beg+mne*M-1),[mne,M])';
        for i=1:M%码字所有电平都满足阈值条件，称为好码，记为第一类
            sumReliability(i) = sum(reliablityReconstrct(i,:));
            if sumReliability(i) == mne
                flag1(i) = 1;%flag1记录第一类好码
            end
        end
        [reliabilitySort, index] = sort(sumReliability(1:i));%根据可靠度排序
        id1 = find(flag1==1);
%         category = histc(reliabilitySort,unique(reliabilitySort));
        if length(id1) < 2*me %至少有两个满足电平条件的码字，才能填个循环移位组成个长条矩阵，因为1个码字最多只能构成一个方阵
            id1 = index(1:2*me);
        end
        P = zeros(1,M);P1 = zeros(1,M);
        for ii = 1:M
                [~,pos] = find(abs(x_binReconstrct(ii,:))==min(abs(x_binReconstrct(ii,:))));
                if msgRxReconstrct(ii,pos)==1
                    pa = -2;
                else
                    pa = 2;
                end
                P(ii) = log(exp(1/x_binReconstrct(ii,pos)*pa));
                P1(ii) = abs(x_binReconstrct(ii,pos));
        end
        [Y,I] = sort(P);%将数据从大到小排列,'descend'
        [Y1,I1] = sort(P1,'descend');%简化的MA模块
%         id = intersect(I(:,1:2*me),id1);
        id = [];
        for kkk = 1:2*me
           if ~isempty (intersect(I(kkk), id1))
               id = [id, I(kkk)];
           end
        end
        if length(id)>me
            id = id(1:me);
        end
        %unique([I(:,1:2*me),id1]);%setdiff(1:M,ceil(((pp-beg+2-1)./mne)));% unique([I(:,1:2*me),id])等同于union(a,b)
%         id = intersect(id1,setdiff(1:M,ceil(((pp-beg+2-1)./mne))));
        if i >= mne
            weightMartix = msgRxReconstrct(union(I(:,1:mne),index(:,1:mne)),:);%(index(1:ceil(me*ne/2)),:);
        else
            weightMartix = msgRxReconstrct();
        end
        msgRxReconstrct1 = msgRxReconstrct;
        %如果满足电平条件的数目不足，就根据其循环移位特性把现有的数据循环扩充
        if length(id) < mne
            msgRxReconstrct1 = msgRxReconstrct1(id,:);
            [ro, col] = size(msgRxReconstrct1);
            msgRxCircle = zeros(2*mne,col);%主要是开辟一个较长的竖条矩阵
            for j = 1:col
                msgRxCircle(ro*(j-1)+1:ro*j,:)=circshift(msgRxReconstrct1,[0,me*(j-1)]);
                if ro*j >= mne
                    break;
                end
            end %gallery('circul',h)可实现对向量h的循环移位
            msgRxReconstrct1 = msgRxCircle(1:mne,:);
            %以下是对可靠度较高的数据组成的矩阵进行GFFT
%             vector = 0:ne-1;
%             msgReReshapeForGFFT=zeros(length(id),2^me-1);
%                         for i=1:mne
%                             for j = 1:2^me-1
%                                 x2=msgRxReconstrct1(i,me*(j-1)+1:me*j); 
%                                 msgReReshapeForGFFT(i,j)=bin2dec(num2str(x2));%msgRe——硬判决后接收信息的十进制表示
%                             end
%                         end
%             Vij0 = GFFT_RS(me, mne, msgReReshapeForGFFT,vector,11,1);
%                     Vij0duble = double(Vij0.x);
        else
            msgRxReconstrct1 = msgRxReconstrct1(id(1:mne),:);
        end
%         [Vij] = GFFT_RS(me, length(id), msgRx,vector,prim,flag);
% 求GFFT
%         vector = 0:ne-1;
%         msgRxReconstrctDec = bit2Dec(msgRxReconstrct,me);
%         Vij0 = GFFT_RS(me, Ncode, msgRxReconstrctDec,vector,11,1);
%         Vij0duble = double(Vij0.x);
        % 用bit求秩
        gfmsgRx1 = gf(msgRxReconstrct1,me);
        msgRxRank = rank(gfmsgRx1);
%         msgRxReconstrct = msgRxReconstrct1(id,:);        
        %以下是通过特征值求秩，测试未成功
%         [~,y] = eig(gfmsgRx);
%         featuresValue = diag(y);
%         rankByFeatures = length(find(featuresValue~=0));
%         isequal(msgRxRank, rankByFeatures)
end

function midPosition = FindThreePosition(firtPosition, endPosition)
    length = endPosition - firtPosition +1;
    if mod(length,2)==1 %若me为奇数，ne*me也为奇数
        midPosition = (endPosition + firtPosition)/2;
    end
    if mod(length,2)==0 %若m为偶数，ne*me也为偶数
        a = firtPosition+length/2;
        midPosition = [a - 1,a];
    end
        
end

function Dec = bit2Dec(bitstream,m)%把接收到的二进制码流转换成十进制
    [row,col] = size(bitstream);
    for i =1:row
        for j = 1:col/m
            bin = bitstream(i,m*(j-1)+1:m*j);
            character = int2str(bin);
            Dec(i,j) = bin2dec(character);
        end
    end
end

function Ps = RankRandomBinMat(s,l)
% 求随机二进制矩阵l*l的秩的分布概率
% Ps代表矩阵的秩为l-s的概率
chengji1 = zeros(1,s);
chengji2 = zeros(1,l-s);
for i=1:l
    if i<= s
        chengji1(i) = (1-2^(-i))^(-1);
    else
        chengji2(i-s) = 1-2^(-i);
    end
end
Ps = 2^(-s^2)*prod(chengji1,2)*prod(chengji2,2);%prod(A,2)对矩阵A按行连乘
end
