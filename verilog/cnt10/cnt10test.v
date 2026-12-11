module cnt10_tb;
    reg clk,rst,ena;
    wire [3:0]q;
    wire cout;
    cnt10 U1(clk,rst,ena,q,cout);
    always #50 clk=~clk;
    initial begin
        clk=0;rst=0;ena=1;
        #1200 rst=1;
        #120 rst=0;
        #2000 ena=0;
        #200 ena=1;
        #20000 $finish;
    end
endmodule

