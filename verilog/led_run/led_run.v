module led_run(
    Clk,
    Reset_n,
    Led
);

    input Clk;
    input Reset_n;
    output reg [3:0] Led;

    reg [24:0]counter;

always @(posedge Clk or negedge Reset_n) begin
    if (!Reset_n) begin
        counter <= 0;
    end else if(counter == 25_000_000-1) begin
        counter <= 0;
    end else begin
        counter <= counter + 1'd1;
    end
end

always @(posedge Clk or negedge Reset_n) begin
    if (!Reset_n) 
        Led <= 4'b1110;
    else if(counter == 25_000_000-1) begin
        if((Led == 4'b0111) | (Led == 4'b1111))
            Led <= 4'b1110;
        else
            Led <={Led[2:0],1'b1};
    end
end


endmodule
