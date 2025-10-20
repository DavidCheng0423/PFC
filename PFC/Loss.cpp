
#include "Loss.h"
#include <iostream>
#include <vector>
#include <cmath>
#include <fstream>
#include <string>
#include <sstream>
 
//Loss包括文件读取和MSE、MAE等Loss及梯度的计算方法

Loss::Loss(){
    this->r=5.0;
}

Loss::Loss(std::vector<double> exp, std::vector<double> fit){
    experimental = exp;
    fitted = fit;
}
 
/**
 * 计算平均绝对误差（MAE）
 * @param experimental 实验点数据
 * @param fitted 拟合点数据
 * @return 平均绝对误差值
 */
double Loss::LossMSE(const std::vector<double>& experimental,
                   const std::vector<double>& fitted) {
    // 检查数据长度是否一致
    if (experimental.size() != fitted.size()) {
        throw std::invalid_argument("数据长度不一致！");
    }
    
    if (experimental.empty()) {
        throw std::invalid_argument("数据为空！");
    }
    
    size_t n = experimental.size();
    double sum_absolute = 0.0;
    
    // 计算绝对误差和
    for (size_t i = 0; i < n; ++i) {
        sum_absolute += std::abs(experimental[i] - fitted[i]);
    }
    
    // 返回平均绝对误差
    return sum_absolute / n;
}

// 构造函数
Loss::Loss() : lineCount(0) {
    // 成员变量已在初始化列表中初始化
}

void Loss::FileRead(const std::string& filePath, char delimiter) {
    // 清空现有数据
    clearData();
    
    std::ifstream file(filePath);
    
    if (!file.is_open()) {
        std::cerr << "错误：无法打开文件 " << filePath << std::endl;
        return;
    }
    
    std::string line;
    int currentLine = 0;
    
    while (std::getline(file, line)) {
        currentLine++;
        line = trim(line);
        
        // 跳过空行和注释行（以#开头的行）
        if (line.empty() || line[0] == '#') {
            continue;
        }
        
        std::istringstream iss(line);
        std::string expStr, fitStr;
        
        // 根据分隔符读取两个字符串
        if (std::getline(iss, expStr, delimiter) && 
            std::getline(iss, fitStr)) {
            
            expStr = trim(expStr);
            fitStr = trim(fitStr);
            
            try {
                double expValue = std::stod(expStr);
                double fitValue = std::stod(fitStr);
                
                experimental.push_back(expValue);
                fitted.push_back(fitValue);
                lineCount++;
            } catch (const std::exception& e) {
                std::cerr << "警告：第 " << currentLine << " 行数据转换错误: " 
                          << e.what() << std::endl;
            }
        } else {
            std::cerr << "警告：第 " << currentLine << " 行格式错误，已跳过" << std::endl;
        }
    }
    
    file.close();
    
    // 验证数据一致性
    if (experimental.size() != fitted.size()) {
        std::cerr << "错误：experimental(" << experimental.size() 
                  << ")和fitted(" << fitted.size() 
                  << ")数据长度不一致" << std::endl;
        clearData();
    } else {
        std::cout << "成功读取 " << lineCount << " 行数据" << std::endl;
    }
}

int Loss::getLineCount() const {
    return lineCount;
}

const std::vector<double>& Loss::getExperimental() const {
    return experimental;
}

const std::vector<double>& Loss::getFitted() const {
    return fitted;
}

void Loss::clearData() {
    lineCount = 0;
    experimental.clear();
    fitted.clear();
}

std::string Loss::trim(const std::string& str) {
    size_t start = str.find_first_not_of(" \t\n\r");
    if (start == std::string::npos) return "";
    
    size_t end = str.find_last_not_of(" \t\n\r");
    return str.substr(start, end - start + 1);
}