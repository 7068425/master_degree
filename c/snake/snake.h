#ifndef __SNAKE_H__
#define __SNAKE_H__

#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <conio.h>
#include <Windows.h>

#define WIDE 60		//宽度
#define HIGH 20		//高度

//一个身体的对象
struct BODY {
	int X;
	int Y;
};

//定义蛇对象
struct SNAKE {
	struct BODY body[WIDE * HIGH];
	int size;
}snake;		//一个蛇对象

//定义食物对象
struct FOOD {
	int X;
	int Y;
}food;		//一个食物对象

int score = 0;   //分数

int kx = 0;		//用户按下asdw任意一个按键所得到的坐标值
int ky = 0;

int lastX = 0;		//蛇尾的坐标
int lastY = 0;

int sleepSecond = 400;

//声明函数
void initSnake(void);		//定义初始化蛇函数
void initFood(void);		//食物的初始化函数
void initUI(void);			//初始化界面控件
void playGame(void);		//启动游戏
void initWall(void);		//初始化墙
void showScore(void);		//显示分数


#endif 