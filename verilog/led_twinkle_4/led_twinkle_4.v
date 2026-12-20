module led_twinkle_4(
    Clk,
    Reset_n,
    Led
);

    input Clk;
    input Reset_n;
    output [3:0] Led;

    led_twinkle led_twinkle_inst0(
        .Clk(Clk),
        .Reset_n(Reset_n),
        .Led(Led[0])
    );

    led_twinkle 
    #(
        .MCNT(12499999)
    )
    led_twinkle_inst1(
        .Clk(Clk),
        .Reset_n(Reset_n),
        .Led(Led[1])
    );

    led_twinkle led_twinkle_inst2(
        .Clk(Clk),
        .Reset_n(Reset_n),
        .Led(Led[2])
    );

    defparam led_twinkle_inst2.MCNT = 6249999;

    led_twinkle led_twinkle_inst3(
        .Clk(Clk),
        .Reset_n(Reset_n),
        .Led(Led[3])
    );

    defparam led_twinkle_inst3.MCNT = 2500000-1;

endmodule
