`timescale 1ns / 1ns

module led_twinkle_4_tb();

    reg Clk;
    reg Reset_n;
    wire [3:0]Led;

    led_twinkle_4 led_twinkle_4(
        .Clk(Clk),
        .Reset_n(Reset_n),
        .Led(Led)
    );

    initial Clk = 1;
    always #10 Clk = ~Clk;

    initial begin
        Reset_n = 0;
        #201 Reset_n = 1;
        #40_000_000;
        $stop;
    end

endmodule


