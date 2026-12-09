library(glmnet)
library(lmtest)
dir.create("img", showWarnings = FALSE)

df <- read.csv("diabetes.csv")
train <- df[df$split == "train", ]
test  <- df[df$split == "test", ]
train$split <- NULL
test$split  <- NULL

cat("Train:", nrow(train), " Test:", nrow(test), "\n")

cechy <- setdiff(names(train), "target")
srednie <- sapply(train[cechy], mean)
odch    <- sapply(train[cechy], sd)
X_train <- scale(as.matrix(train[cechy]), center = srednie, scale = odch)
X_test  <- scale(as.matrix(test[cechy]),  center = srednie, scale = odch)
y_train <- train$target
y_test  <- test$target

metryki <- function(y, y_pred) {
  c(R2  = 1 - sum((y - y_pred)^2) / sum((y - mean(y))^2),
    MSE = mean((y - y_pred)^2),
    MAE = mean(abs(y - y_pred)))
}

model_lm <- lm(target ~ ., data = train)
summary(model_lm)

set.seed(42)
cv_ridge <- cv.glmnet(X_train, y_train, alpha = 0)
cv_lasso <- cv.glmnet(X_train, y_train, alpha = 1)
cat("lambda Ridge:", cv_ridge$lambda.min, " lambda Lasso:", cv_lasso$lambda.min, "\n")

pred_lm    <- predict(model_lm, newdata = test)
pred_ridge <- as.vector(predict(cv_ridge, X_test, s = "lambda.min"))
pred_lasso <- as.vector(predict(cv_lasso, X_test, s = "lambda.min"))

wyniki <- rbind(Linear = metryki(y_test, pred_lm),
                Ridge  = metryki(y_test, pred_ridge),
                Lasso  = metryki(y_test, pred_lasso))
print(round(wyniki, 3))

png("img/r_dopasowanie.png", width = 1200, height = 400)
par(mfrow = c(1, 3))
for (nazwa in c("Linear", "Ridge", "Lasso")) {
  pred <- list(Linear = pred_lm, Ridge = pred_ridge, Lasso = pred_lasso)[[nazwa]]
  plot(test$bmi, y_test, col = "steelblue", pch = 16, xlab = "bmi", ylab = "target",
       main = paste0(nazwa, " (R2 = ", round(wyniki[nazwa, "R2"], 3), ")"))
  points(test$bmi, pred, col = "orange", pch = 16)
  legend("topleft", legend = c("True", "Pred"), col = c("steelblue", "orange"), pch = 16)
}
dev.off()

png("img/r_sciezki.png", width = 1200, height = 500)
par(mfrow = c(1, 2))
plot(cv_ridge$glmnet.fit, xvar = "lambda", label = TRUE, main = "Ridge")
plot(cv_lasso$glmnet.fit, xvar = "lambda", label = TRUE, main = "Lasso")
dev.off()

coefficients <- as.vector(coef(cv_ridge, s = "lambda.min"))
importance <- abs(coefficients[-1])
names(importance) <- cechy
print(round(sort(importance, decreasing = TRUE), 2))

png("img/r_waznosc.png", width = 800, height = 500)
barplot(importance, main = "Waznosc cech (Ridge, dane standaryzowane)", ylab = "|wspolczynnik|")
dev.off()

residuals_lm <- residuals(model_lm)

png("img/r_reszty.png", width = 800, height = 500)
hist(residuals_lm, breaks = 20, main = "Histogram reszt", xlab = "reszta")
dev.off()

print(shapiro.test(residuals_lm))
print(dwtest(model_lm))

X_train_raw <- as.matrix(train[cechy])
X_test_raw  <- as.matrix(test[cechy])
lam <- cv_ridge$lambda.min
ridge_raw <- glmnet(X_train_raw, y_train, alpha = 0, lambda = lam, standardize = FALSE)
ridge_std <- glmnet(X_train, y_train, alpha = 0, lambda = lam, standardize = FALSE)

skala <- rbind(
  "Ridge skala CSV" = metryki(y_test, as.vector(predict(ridge_raw, X_test_raw))),
  "Ridge z-score"   = metryki(y_test, as.vector(predict(ridge_std, X_test)))
)
print(round(skala, 3))
wsp <- cbind(csv = as.vector(coef(ridge_raw))[-1],
             zscore = as.vector(coef(ridge_std))[-1])
rownames(wsp) <- cechy
print(round(wsp, 3))
