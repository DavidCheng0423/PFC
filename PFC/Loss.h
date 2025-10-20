#ifndef CIRCLE_H
#define CIRCLE_H
 
#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <string>
#include <sstream>

class Loss
{
private:
    int lineCount;  //
    double r;//半径
    std::vector<double> experimental;
    std::vector<double> fitted;
public:
    Loss();//构造函数
    Loss::Loss(std::vector<double> exp, std::vector<double> fit);
    double LossMSE(const std::vector<double> &experimental, const std::vector<double> &fitted);
    // 构造函数
    double LossMSE();   //计算平方差
    
    // 文件读取函数（支持自定义分隔符）
    void FileRead(const std::string& filePath, char delimiter = ' ');
    
    // 获取结果的公共方法
    int getLineCount() const;
    const std::vector<double>& getExperimental() const;
    const std::vector<double>& getFitted() const;
    
    // 清空数据
    void clearData();

    private:
    // 辅助函数：去除字符串两端的空白字符
    std::string trim(const std::string& str);
};
 
#endif
