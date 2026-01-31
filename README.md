r
# ============================================
# Complete SPOT Run - Section 4.7
# اجرای کامل SPOT - بخش ۴.۷
# ============================================

# (S-1) Setup: / راه‌اندازی
fun <- funNoise
lower <- c(-1, -1)  # حدود پایین
upper <- c(1, 1)    # حدود بالا
control <- list(
  OCBA = TRUE,              # فعال‌سازی OCBA
  OCBABudget = 3,           # بودجه OCBA
  replicates = 2,           # تعداد تکرارها
  noise = TRUE,             # تابع پرنویز
  multiStart = 2,           # نقاط شروع چندگانه
  designControl = list(replicates = 2)  # کنترل طراحی
)
control <- spotFillControlList(control, lower, upper)

# (S-2) Initial design: / طراحی اولیه
set.seed(control$seedSPOT)  # تنظیم seed برای تکرارپذیری
x <- control$design(
  x = NULL,
  lower = lower,
  upper = upper,
  control = control$designControl
)
x <- repairNonNumeric(x, control$types)  # تعمیر مقادیر غیرعددی

# (S-3) Eval initial design / ارزیابی طرح اولیه
y <- objectiveFunctionEvaluation(
  x = NULL,
  xnew = x,
  fun = fun,
  control = control
)

# (S-4) Imputation / جایگزینی مقادیر
if (!is.null(control$yImputation$handleNAsMethod)) {
  y <- imputeY(
    x = x,
    y = y,
    control = control
  )
}

# (S-5) Enter spotLoop: / ورود به حلقه SPOT
# (S-6) Initial check: / بررسی اولیه
initialInputCheck(x, fun, lower, upper, control, inSpotLoop = TRUE)
dimension <- length(lower)
con <- spotControl(dimension)
con[names(control)] <- control
control <- con
rm(con)
control <- spotFillControlList(control, lower, upper)

# (S-7) Imputation: / جایگزینی مقادیر
if (!is.null(control$yImputation$handleNAsMethod)) {
  y <- imputeY(
    x = x,
    y = y,
    control = control
  )
}

# (S-8) Counter and logs: / شمارنده و گزارشات
count <- nrow(y)
modelFit <- NA
ybestVec <- rep(min(y[, 1]), count)  # بهترین مقادیر
ySurr <- matrix(NA, nrow = 1, ncol = count)

# (S-9) Termination (while loop): / شرط خاتمه
# (S-10) Subset select: / انتخاب زیرمجموعه
selectRes <- control$subsetSelect(
  x = x,
  y = y[, 1, drop = FALSE],
  control = control$subsetControl
)

# (S-11) Surrogate fit: / ساخت مدل جایگزین
modelFit <- control$model(
  x = selectRes$x,
  y = selectRes$y,
  control = control$modelControl
)

# (S-12) Surrogate optimization function: / تابع بهینه‌سازی روی مدل جایگزین
funSurrogate <- evaluateModel(
  modelFit,
  control$infillCriterion,
  control$verbosity
)

# (S-13) Random starting points: surrogate optimization / نقاط شروع تصادفی
x0 <- getMultiStartPoints(x, y, control)
resSurr <- matrix(NA, nrow = nrow(x0), ncol = ncol(x0) + 1)

# (S-14b) Surrogate optimization: / بهینه‌سازی روی مدل جایگزین
for (i in 1:nrow(x0)) {
  optimResSurr <- control$optimizer(
    x = x0[i, , drop = FALSE],
    funSurrogate,
    lower,
    upper,
    control$optimizerControl
  )
  resSurr[i, ] <- c(optimResSurr$xbest, optimResSurr$ybest)  # ذخیره نتایج
}

# (S-15) Compile surrogate results: / گردآوری نتایج مدل جایگزین
m <- which.min(resSurr[, ncol(x) + 1])  # یافتن بهترین نقطه
xnew <- resSurr[m, 1:ncol(x), drop = FALSE]  # نقطه جدید
ySurrNew <- resSurr[m, ncol(x) + 1]  # مقدار جدید روی مدل جایگزین

# (S-16) Duplicate handling: / مدیریت نقاط تکراری
xnew <- duplicateAndReplicateHandling(xnew, x, lower, upper, control)
xnew <- repairNonNumeric(xnew, control$types)  # تعمیر مقادیر غیرعددی

# (S-17) OCBA / تخصیص بهینه بودجه محاسباتی
if (control$noise & control$OCBA) {
  xnew <- rbind(xnew, repeatsOCBA(
    x, y[, 1, drop = FALSE],
    control$OCBABudget))
}

# (S-18) Evaluate xnew / ارزیابی نقطه جدید
ynew <- tryCatch(
  expr = {
    objectiveFunctionEvaluation(
      x = x,
      xnew = xnew,
      fun = fun,
      control = control
    )
  },
  error = function(e) {
    message("Error in objectiveFunctionEvaluation()!")  # خطا در ارزیابی
    print(e)
    if (!is.null(control$yImputation$handleNAsMethod)) {
      message("Error will be corrected.")  # تصحیح خطا
      n <- nrow(xnew)
      m <- ncol(y)
      return(matrix(rep(NA, m * n), nrow = n))
    }
  }
)

# (S-19) Impute / جایگزینی مقادیر
colnames(xnew) <- colnames(x)
x <- rbind(x, xnew)  # اضافه کردن نقطه جدید
y <- rbind(y, ynew)  # اضافه کردن مقدار جدید
if (!is.null(control$yImputation$handleNAsMethod)) {
  y <- imputeY(
    x = x,
    y = y,
    control = control
  )
}

# (S-20) Update counter, logs, etc. / به‌روزرسانی شمارنده و گزارشات
ySurr <- c(ySurr, ySurrNew)
count <- count + nrow(ynew)
indexBest <- which.min(y[, 1, drop = FALSE])  # یافتن بهترین
ybestVec <- c(ybestVec, y[indexBest, 1, drop = FALSE])

## END while loop / پایان حلقه

# (S-21) Reporting after while loop in spotLoop / گزارش‌دهی پس از حلقه
if (ncol(y) > 1) {
  logInfo <- y[, -1, drop = FALSE]  # اطلاعات اضافی
} else {
  logInfo <- NA
}

if (length(control$transformFun) > 0) {
  xt <- transformX(xNat = x, fn = control$transformFun)  # تبدیل پارامترها
} else {
  xt <- NA
}

# (S-22) OCBA-based selection of the best / انتخاب بهترین بر اساس OCBA
if (control$noise & control$OCBA) {
  ocbaRes <- ocbaRanking(
    x = x,
    y = y,
    fun = fun,
    control = control
  )
  control$xBestOcba <- ocbaRes[1, 1:(ncol(ocbaRes) - 1)]  # بهترین x بر اساس OCBA
  control$yBestOcba <- ocbaRes[1, ncol(ocbaRes)]  # بهترین y بر اساس OCBA
}

# Compile results in spotLoop / گردآوری نتایج در حلقه SPOT
result <- list(
  xbest = x[indexBest, , drop = FALSE],  # بهترین x
  ybest = y[indexBest, 1, drop = FALSE],  # بهترین y
  xBestOcba = matrix(control$xBestOcba, ncol = length(lower)),  # بهترین OCBA x
  yBestOcba = matrix(control$yBestOcba, ncol = length(lower)),  # بهترین OCBA y
  x = x,  # تمام نقاط x
  xt = xt,  # نقاط تبدیل‌شده
  y = y[, 1, drop = FALSE],  # تمام مقادیر y
  logInfo = logInfo,  # اطلاعات گزارش
  count = count,  # تعداد ارزیابی‌ها
  msg = "budget exhausted",  # پیام خاتمه
  modelFit = modelFit,  # مدل برازش‌شده
  ybestVec = ybestVec,  # تاریخچه بهترین مقادیر
  ySurr = ySurr  # مقادیر روی مدل جایگزین
)

## END spotLoop() / پایان حلقه SPOT

# (S-23) Direct optimization if budget allows / بهینه‌سازی مستقیم اگر بودجه اجازه دهد
if (control$directOptControl$funEvals > 0) {
  xbest <- result$xbest
  if (!is.null(control$directOptControl$eval_g_ineq) &&
      control$directOptControl$opts$algorithm == "NLOPT_GN_ISRES" &
      control$directOptControl$eval_g_ineq(xbest) < 0) {
    x0 <- NULL
  } else {
    x0 <- xbest  # نقطه شروع بهینه‌سازی مستقیم
  }
  
  # Direct optimization on the real fun / بهینه‌سازی مستقیم روی تابع واقعی
  optimResDirect <- control$directOpt(
    x = x0,
    fun = fun,
    lower = lower,
    upper = upper,
    control$directOptControl
  )
  
  # (S-24) Update results with direct optimization / به‌روزرسانی نتایج با بهینه‌سازی مستقیم
  if (result$ybest > optimResDirect$ybest) {
    result$xbest <- optimResDirect$xbest  # به‌روزرسانی بهترین x
    result$ybest <- optimResDirect$ybest  # به‌روزرسانی بهترین y
  }
  result$x <- rbind(result$x, optimResDirect$x)  # اضافه کردن نقاط جدید
  result$y <- rbind(result$y, optimResDirect$y)  # اضافه کردن مقادیر جدید
}

# The result from one spotLoop is saved in the variable result / نتیجه در متغیر result ذخیره می‌شود
result
