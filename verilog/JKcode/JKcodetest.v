module tb_JKcodetest;
reg clk;
reg rst;
reg j;
reg k;
wire q;
JKcode uut(q,j,k,clk,rst);
always begin
    #5 clk = ~clk;
end
initial begin
    clk = 0;
    rst = 1;
    j=0;
    k=0;
    #10 rst=0;
    #10 rst=1;
    #10 j=0;k=0;
    #10 j=0;k=1;
    #10 j=1;k=0;
    #10 j=1;k=1;
    #10 j=0;k=0;
    #20 $stop;
end

endmodule

