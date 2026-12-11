module cnt10(clk,rst,ena,q,cout);
    input clk,rst,ena;
    output [3:0] q;
    output cout;
    reg [3:0] q;
    always @(posedge clk or posedge rst)
        begin
            if(rst) q=4'b0000;
            else if(ena) 
                begin
                    if(q<9) q=q+1;
                    else q=0;
                end
        end
        assign cout=q[3]&q[0];
endmodule
