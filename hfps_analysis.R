# =============================================================================
# NHÓM 3A — Phân tích Binary Choice: Cú sốc thu nhập và cắt giảm tiêu dùng
# Dữ liệu: Vietnam Urban HFPS Round 7 (2022) — N = 3,791
# =============================================================================

# A. Cài đặt thư viện và đọc dữ liệu -----------------------------------------

# install.packages(c('mfx','car','pscl','ResourceSelection',
#                    'lmtest','sandwich','stargazer','marginaleffects','psych'))

library(mfx)
library(car)
library(pscl)
library(ResourceSelection)
library(lmtest)
library(sandwich)
library(stargazer)
library(psych)
library(marginaleffects)

data <- read.csv("C:/Users/admin/Downloads/hfps_final_v3.csv")

# B. Thống kê mô tả -----------------------------------------------------------

vars_desc <- c('cut_consumption','income_shock','low_resilience',
               'hhsize','has_child','employed',
               'male','ethnic_kinh','renter','covid_recent')

psych::describe(data[, vars_desc], fast = TRUE)
# Bảng chéo — tỷ lệ cắt giảm theo nhóm
tapply(data$cut_consumption, data$income_shock, mean)
tapply(data$cut_consumption, data$low_resilience, mean)
table(data$income_shock)
table(data$low_resilience)
# C. Mô hình Probit cơ sở (Bảng 2) -------------------------------------------

eq_base <- cut_consumption ~ income_shock + low_resilience + hhsize +
  has_child + employed + male + ethnic_kinh +
  renter + covid_recent +
  reg_red_river + reg_midlands + reg_central_coast +
  reg_cent_highlands + reg_southeast

# Base region: Đồng bằng sông Cửu Long (Mekong Delta)

probit_base <- glm(eq_base, data = data, family = binomial(link = 'probit'))

# Hệ số với Robust SE (HC3)
coeftest(probit_base, vcov = vcovHC(probit_base, type = 'HC3'))

# D. Average Marginal Effects (AME) -------------------------------------------
# atmean = FALSE: tính AME trung bình trên toàn mẫu (đúng theo hướng dẫn giảng dạy)

probit_ame <- probitmfx(eq_base, data = data, atmean = FALSE)
print(probit_ame)

# E. Biến tương tác (Mô hình 2 — RQ2) ----------------------------------------

eq_inter <- update(eq_base, . ~ . + income_shock:low_resilience)
probit_inter <- glm(eq_inter, data = data, family = binomial(link = 'probit'))
coeftest(probit_inter, vcov = vcovHC(probit_inter, type = 'HC3'))

# KHÔNG dùng probitmfx để diễn giải interaction:
# trong Probit phi tuyến, hệ số tương tác ≠ marginal effect (Ai & Norton, 2003)
# Dùng marginaleffects để tính đúng:

# AME của income_shock, chia theo nhóm low_resilience
slopes_result <- avg_slopes(probit_inter,
                            variables = "income_shock",
                            by        = "low_resilience")
print(slopes_result)

# Kiểm định sự khác biệt AME giữa 2 nhóm (low_res=0 vs low_res=1)
hypotheses(slopes_result, "b1 = b2")

# F. Kiểm tra đa cộng tuyến (VIF) ---------------------------------------------

lpm <- lm(eq_base, data = data)
vif(lpm)   # VIF > 10: vấn đề nghiêm trọng

# G. Goodness of Fit ----------------------------------------------------------

pR2(probit_base)                                               # McFadden Pseudo-R²
hoslem.test(data$cut_consumption, fitted(probit_base), g = 10) # Hosmer-Lemeshow

# H. Logit (Robustness — Bảng 4) ----------------------------------------------

logit_base <- glm(eq_base, data = data, family = binomial(link = 'logit'))
coeftest(logit_base, vcov = vcovHC(logit_base, type = 'HC3'))

logit_ame <- logitmfx(eq_base, data = data, atmean = FALSE)
print(logit_ame)

# I. Linear Probability Model — LPM (Robustness — Bảng 4) --------------------

lpm_robust <- lm(eq_base, data = data)
coeftest(lpm_robust, vcov = vcovHC(lpm_robust, type = 'HC3'))

# J. Robustness: income_decrease_sev (mức độ giảm thu nhập ordinal 0–4) ------
# Gán 0 cho hộ không báo cáo giảm (income_shock = 0); 1–4 từ s6q4d
# 59 obs Don't know bị loại → N = 3,732

eq_sev <- update(eq_base, . ~ . - income_shock + income_decrease_sev)
df_sev  <- data[!is.na(data$income_decrease_sev), ]
probit_sev <- glm(eq_sev, data = df_sev, family = binomial('probit'))
probitmfx(eq_sev, data = df_sev, atmean = FALSE)

# K. Subsample analysis -------------------------------------------------------

# K1. Subsample hộ có vs không có trẻ em (heterogeneity — MT3)
# Lưu ý: bỏ has_child khỏi formula vì là hằng số trong từng subsample
# (has_child == 1 trong nhóm có trẻ, has_child == 0 trong nhóm không có trẻ)
# → mfx sẽ báo lỗi ma trận nếu giữ nguyên

eq_child <- cut_consumption ~ income_shock + low_resilience + hhsize +
  employed + male + ethnic_kinh + renter + covid_recent +
  reg_red_river + reg_midlands + reg_central_coast +
  reg_cent_highlands + reg_southeast

probitmfx(eq_child, data = subset(data, has_child == 1), atmean = FALSE)
probitmfx(eq_child, data = subset(data, has_child == 0), atmean = FALSE)

# K2. Subsample formal vs informal (trả lời RQ3)
# Chỉ lấy employed == 1; bỏ 'employed' khỏi formula vì là hằng số trong subsample
# Base group sạch: lao động phi chính thức đang đi làm (formal_emp == 0)

eq_sub <- cut_consumption ~ income_shock + low_resilience + hhsize +
  has_child + male + ethnic_kinh + renter + covid_recent +
  reg_red_river + reg_midlands + reg_central_coast +
  reg_cent_highlands + reg_southeast

probitmfx(eq_sub,
          data   = subset(data, employed == 1 & formal_emp == 1),
          atmean = FALSE)

probitmfx(eq_sub,
          data   = subset(data, employed == 1 & formal_emp == 0),
          atmean = FALSE)

# L. Xuất bảng kết quả (stargazer — Bảng 4) ----------------------------------

stargazer(probit_base, logit_base, lpm_robust,
          type             = 'text',
          column.labels    = c('Probit', 'Logit', 'LPM'),
          dep.var.labels   = 'Cat giam tieu dung (=1)',
          covariate.labels = c(
            'Cu soc thu nhap (=1)',
            'Tiet kiem thap <1 thang (=1)',
            'Quy mo ho (so nguoi)',
            'Co tre em (=1)',
            'Co viec lam (=1)',
            'Chu ho nam (=1)',
            'Nguoi Kinh (=1)',
            'Thue nha (=1)',
            'Co thanh vien nhiem COVID 30 ngay (=1)',
            'DB song Hong', 'Trung du phia Bac',
            'BTB va DH mien Trung', 'Tay Nguyen', 'Dong Nam Bo'
          ),
          omit.stat = c('f', 'ser'),
          notes     = c('Robust SE (HC3). Base region: DB song Cuu Long.',
                        '* p<0.1, ** p<0.05, *** p<0.01'))
