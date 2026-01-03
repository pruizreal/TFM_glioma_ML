# Librerías

library(bonsai)
library(car)
library(caret)
library(dplyr)
library(fastshap)
library(ggplot2)
library(here)
library(kknn)
library(magrittr)
library(nnet)
library(pROC)
library(randomForest)
library(ranger)
library(rsample)
library(themis)
library(tidymodels)
library(xgboost)
library(yardstick)

# Datos

datos_inicial <- read.csv(here("TCGA_GBM_LGG_Mutations_all.csv"))

# Análisis Exploratorio de Datos (EDA)

summary(datos_inicial)

str(datos_inicial)

lapply(datos_inicial[, !(names(datos_inicial) %in% c("Age_at_diagnosis", "Case_ID", "Project"))], unique)

na_age <- datos_inicial[!grepl("^[0-9]", datos_inicial$Age_at_diagnosis), ]
unique(na_age$Age_at_diagnosis)


datos_inicial_no_na <- datos_inicial[!apply(datos_inicial, 1, function(x) any(x %in% c("--", "not reported"))), ]

datos_EDA <- data.frame(matrix(ncol = 0, nrow = nrow(datos_inicial_no_na)))

datos_EDA$Grade <- as.integer(datos_inicial_no_na$Grade == "GBM")
datos_EDA$Gender <- as.integer(datos_inicial_no_na$Gender == "Female")
datos_EDA$Race <- as.integer(factor(datos_inicial_no_na$Race, levels = c("white", "black or african american", "american indian or alaska native", "asian")))
datos_EDA$Age <- as.numeric(gsub(" .*", "", datos_inicial_no_na$Age_at_diagnosis))
datos_EDA$IDH1 <- as.integer(datos_inicial_no_na$IDH1 == "MUTATED")
datos_EDA$TP53 <- as.integer(datos_inicial_no_na$TP53 == "MUTATED")
datos_EDA$ATRX <- as.integer(datos_inicial_no_na$ATRX == "MUTATED")
datos_EDA$PTEN <- as.integer(datos_inicial_no_na$PTEN == "MUTATED")
datos_EDA$EGFR <- as.integer(datos_inicial_no_na$EGFR == "MUTATED")
datos_EDA$CIC <- as.integer(datos_inicial_no_na$CIC == "MUTATED")
datos_EDA$MUC16 <- as.integer(datos_inicial_no_na$MUC16 == "MUTATED")
datos_EDA$PIK3CA <- as.integer(datos_inicial_no_na$PIK3CA == "MUTATED")
datos_EDA$NF1 <- as.integer(datos_inicial_no_na$NF1 == "MUTATED")
datos_EDA$PIK3R1 <- as.integer(datos_inicial_no_na$PIK3R1 == "MUTATED")
datos_EDA$FUBP1 <- as.integer(datos_inicial_no_na$FUBP1 == "MUTATED")
datos_EDA$RB1 <- as.integer(datos_inicial_no_na$RB1 == "MUTATED")
datos_EDA$NOTCH1 <- as.integer(datos_inicial_no_na$NOTCH1 == "MUTATED")
datos_EDA$BCOR <- as.integer(datos_inicial_no_na$BCOR == "MUTATED")
datos_EDA$CSMD3 <- as.integer(datos_inicial_no_na$CSMD3 == "MUTATED")
datos_EDA$SMARCA4 <- as.integer(datos_inicial_no_na$SMARCA4 == "MUTATED")
datos_EDA$GRIN2A <- as.integer(datos_inicial_no_na$GRIN2A == "MUTATED")
datos_EDA$IDH2 <- as.integer(datos_inicial_no_na$IDH2 == "MUTATED")
datos_EDA$FAT4 <- as.integer(datos_inicial_no_na$FAT4 == "MUTATED")
datos_EDA$PDGFRA <- as.integer(datos_inicial_no_na$PDGFRA == "MUTATED")


prop.table(table(datos_EDA$Grade))

prop.table(table(datos_EDA$Gender))

prop.table(table(datos_EDA$Race))

prop.table(table(datos_EDA$IDH1))
prop.table(table(datos_EDA$TP53))
prop.table(table(datos_EDA$ATRX))
prop.table(table(datos_EDA$PTEN))
prop.table(table(datos_EDA$EGFR))
prop.table(table(datos_EDA$CIC))
prop.table(table(datos_EDA$MUC16))
prop.table(table(datos_EDA$PIK3CA))
prop.table(table(datos_EDA$NF1))
prop.table(table(datos_EDA$PIK3R1))
prop.table(table(datos_EDA$FUBP1))
prop.table(table(datos_EDA$RB1))
prop.table(table(datos_EDA$NOTCH1))
prop.table(table(datos_EDA$BCOR))
prop.table(table(datos_EDA$CSMD3))
prop.table(table(datos_EDA$SMARCA4))
prop.table(table(datos_EDA$GRIN2A))
prop.table(table(datos_EDA$IDH2))
prop.table(table(datos_EDA$FAT4))
prop.table(table(datos_EDA$PDGFRA))

hist(datos_EDA$Age, main="Histograma", col="lightblue", breaks=30)

boxplot.stats(datos_EDA$Age)$out

# División del conjunto de datos

# 70% para train y un 30% para test

datos_inicial <- datos_inicial[!apply(datos_inicial, 1, function(x) any(x %in% c("--", "not reported"))), ]

set.seed(789)

split <- initial_split(datos_inicial, prop = 0.7, strata = "Grade")
train_inicial <- training(split)
test_inicial  <- testing(split)

table(train_inicial$Grade)
table(test_inicial$Grade)

prop.table(table(train_inicial$Grade))
prop.table(table(test_inicial$Grade))

# Preprocesamiento de Datos

# Codificación de variables categóricas y conversión de variable numérica

train <- data.frame(matrix(ncol = 0, nrow = nrow(train_inicial)))

train$Grade <- as.integer(train_inicial$Grade == "GBM")
train$Grade <- factor(train$Grade, levels = c(0, 1), labels = c("LGG", "GBM"))

train$Gender <- factor(as.integer(train_inicial$Gender == "Female"), levels = c(0, 1), labels = c("Male", "Female"))
train$Race <- factor(train_inicial$Race, 
                     levels = c("white", "black or african american", 
                                "american indian or alaska native", "asian"))

train$Age <- as.numeric(gsub(" .*", "", train_inicial$Age_at_diagnosis))

# Normalización o estandarización de características
  
media_age <- mean(train$Age)
sd_age <- sd(train$Age)

train$Age <- (train$Age - media_age) / sd_age

train$IDH1 <- as.integer(train_inicial$IDH1 == "MUTATED")
train$TP53 <- as.integer(train_inicial$TP53 == "MUTATED")
train$ATRX <- as.integer(train_inicial$ATRX == "MUTATED")
train$PTEN <- as.integer(train_inicial$PTEN == "MUTATED")
train$EGFR <- as.integer(train_inicial$EGFR == "MUTATED")
train$CIC <- as.integer(train_inicial$CIC == "MUTATED")
train$MUC16 <- as.integer(train_inicial$MUC16 == "MUTATED")
train$PIK3CA <- as.integer(train_inicial$PIK3CA == "MUTATED")
train$NF1 <- as.integer(train_inicial$NF1 == "MUTATED")
train$PIK3R1 <- as.integer(train_inicial$PIK3R1 == "MUTATED")
train$FUBP1 <- as.integer(train_inicial$FUBP1 == "MUTATED")
train$RB1 <- as.integer(train_inicial$RB1 == "MUTATED")
train$NOTCH1 <- as.integer(train_inicial$NOTCH1 == "MUTATED")
train$BCOR <- as.integer(train_inicial$BCOR == "MUTATED")
train$CSMD3 <- as.integer(train_inicial$CSMD3 == "MUTATED")
train$SMARCA4 <- as.integer(train_inicial$SMARCA4 == "MUTATED")
train$GRIN2A <- as.integer(train_inicial$GRIN2A == "MUTATED")
train$IDH2 <- as.integer(train_inicial$IDH2 == "MUTATED")
train$FAT4 <- as.integer(train_inicial$FAT4 == "MUTATED")
train$PDGFRA <- as.integer(train_inicial$PDGFRA == "MUTATED")

# Tratamiento de valores faltantes y atípicos

# No se encontraron valores atípicos en el EDA

train <- na.omit(train)

# Selección de variables relevantes

# Detección de multicolinealidad

X_new <- train
X_new$Grade_num <- as.integer(X_new$Grade == "GBM")

modelo_vif <- lm(Grade_num ~ . - Grade, data = X_new)
vif(modelo_vif)

# Algoritmos de importancia de características

train$Grade <- factor(as.integer(train_inicial$Grade == "GBM"), levels = c(0, 1), labels = c("LGG", "GBM"))
modelo_randomforest <- randomForest(Grade ~ ., data = train, ntree = 500, mtry = 5, importance = TRUE)
modelo_randomforest

importancia <- randomForest::importance(modelo_randomforest)
importancia_ordenada <- importancia[order(importancia[, 3], decreasing = TRUE), ]
importancia_ordenada

# Balanceo de clases

# La variable Grade presenta un desbalance leve \< 20% (14.4%) por lo que nos será necesario aplicar ninguna técnica de balanceo

# Datos test

test <- data.frame(matrix(ncol = 0, nrow = nrow(test_inicial)))

test$Grade <- as.integer(test_inicial$Grade == "GBM")
test$Grade <- factor(test$Grade, levels = c(0, 1), labels = c("LGG", "GBM"))

test$Gender <- factor(as.integer(test_inicial$Gender == "Female"), levels = c(0, 1), labels = c("Male", "Female"))
test$Race <- factor(test_inicial$Race, 
                    levels = c("white", "black or african american", 
                               "american indian or alaska native", "asian"))

test$Age <- as.numeric(gsub(" .*", "", test_inicial$Age_at_diagnosis))


# Normalización en test

test$Age <- (test$Age - media_age) / sd_age

test$IDH1 <- as.integer(test_inicial$IDH1 == "MUTATED")
test$TP53 <- as.integer(test_inicial$TP53 == "MUTATED")
test$ATRX <- as.integer(test_inicial$ATRX == "MUTATED")
test$PTEN <- as.integer(test_inicial$PTEN == "MUTATED")
test$EGFR <- as.integer(test_inicial$EGFR == "MUTATED")
test$CIC <- as.integer(test_inicial$CIC == "MUTATED")
test$MUC16 <- as.integer(test_inicial$MUC16 == "MUTATED")
test$PIK3CA <- as.integer(test_inicial$PIK3CA == "MUTATED")
test$NF1 <- as.integer(test_inicial$NF1 == "MUTATED")
test$PIK3R1 <- as.integer(test_inicial$PIK3R1 == "MUTATED")
test$FUBP1 <- as.integer(test_inicial$FUBP1 == "MUTATED")
test$RB1 <- as.integer(test_inicial$RB1 == "MUTATED")
test$NOTCH1 <- as.integer(test_inicial$NOTCH1 == "MUTATED")
test$BCOR <- as.integer(test_inicial$BCOR == "MUTATED")
test$CSMD3 <- as.integer(test_inicial$CSMD3 == "MUTATED")
test$SMARCA4 <- as.integer(test_inicial$SMARCA4 == "MUTATED")
test$GRIN2A <- as.integer(test_inicial$GRIN2A == "MUTATED")
test$IDH2 <- as.integer(test_inicial$IDH2 == "MUTATED")
test$FAT4 <- as.integer(test_inicial$FAT4 == "MUTATED")
test$PDGFRA <- as.integer(test_inicial$PDGFRA == "MUTATED")

test <- na.omit(test)

# Construcción y Evaluación de Modelos

set.seed(123)

folds <- vfold_cv(train, v = 5, strata = Grade)

mod_log <- logistic_reg()   %>% set_engine("glm")      %>% set_mode("classification")
mod_svm <- svm_rbf()        %>% set_engine("kernlab")  %>% set_mode("classification")
mod_rf  <- rand_forest()    %>% set_engine("ranger")   %>% set_mode("classification")
mod_knn <- nearest_neighbor() %>% set_engine("kknn")   %>% set_mode("classification")
mod_mlp <- mlp()            %>% set_engine("nnet")     %>% set_mode("classification")
mod_xgb <- boost_tree()     %>% set_engine("xgboost")  %>% set_mode("classification")
mod_lgbm <- boost_tree() %>% set_engine("lightgbm") %>% set_mode("classification")
mod_cat  <- boost_tree() %>% set_engine("catboost")  %>% set_mode("classification")

metricas <- metric_set(
  yardstick::accuracy,
  yardstick::recall,
  yardstick::f_meas,
  yardstick::roc_auc
)
options(yardstick.event_first = "second")

eval_por_fold <- function(modelo, nombre){
  res <- workflow() %>%
    add_model(modelo) %>%
    add_formula(Grade ~ .) %>%
    fit_resamples(resamples = folds, 
                  metrics = metricas,
                  control = control_resamples(save_pred = TRUE))
  
  met_fold <- collect_metrics(res) %>% 
    dplyr::mutate(model = nombre)
  
  return(met_fold)
}

metricas_por_fold <- dplyr::bind_rows(
  eval_por_fold(mod_log, "Logistic"),
  eval_por_fold(mod_svm, "SVM"),
  eval_por_fold(mod_rf, "Random Forest"),
  eval_por_fold(mod_knn, "k-NN"),
  eval_por_fold(mod_mlp, "MLP"),
  eval_por_fold(mod_xgb, "XGBoost"),
  eval_por_fold(mod_lgbm, "LightGBM"),
  eval_por_fold(mod_cat, "CatBoost")
)

print(metricas_por_fold)

# Selección, Optimización e Interpretabilidad del Modelo

# Random Forest mostró el mejor rendimiento global

rf_model <- rand_forest(
  mode = "classification",
  mtry = tune(),
  trees = tune(),
  min_n = tune()
) %>% 
  set_engine("ranger", importance = "impurity")

wf_rf_tune <- workflow() %>%
  add_formula(Grade ~ .) %>%
  add_model(rf_model)

set.seed(123)

rf_grid <- grid_random(
  mtry(range = c(2, 12)),
  trees(range = c(200, 1200)),
  min_n(range = c(2, 15)),
  size = 30
)

rf_tune <- tune_grid(
  wf_rf_tune,
  resamples = folds,
  grid = rf_grid,
  metrics = metricas,
  control = control_grid(save_pred = TRUE)
)

rf_best <- select_best(rf_tune, metric = "roc_auc")
rf_best

rf_final <- finalize_model(rf_model, rf_best)

wf_rf_final <- workflow() %>%
  add_formula(Grade ~ .) %>%
  add_model(rf_final)

X_train <- train %>% select(-Grade)

X_train_num <- X_train
X_train_num[] <- lapply(X_train_num, function(x) {
  if (is.factor(x)) as.integer(x)
  else x
})

fit_rf_final <- fit(wf_rf_final, data = train)

pred_test_class <- predict(fit_rf_final, new_data = test, type = "class")
pred_test_prob  <- predict(fit_rf_final, new_data = test, type = "prob")

rf_native <- extract_fit_parsnip(fit_rf_final)$fit

fit_model <- workflows::extract_fit_parsnip(fit_rf_final)

pred_fun_final <- function(object, newdata) {
  out <- predict(fit_model, new_data = newdata, type = "prob")
  as.numeric(out[[2]])
}

# Cálculo de los valores SHAP

set.seed(123)
shap_train <- fastshap::explain(
  rf_native,
  X = X_train,
  pred_wrapper = pred_fun_final,
  nsim = 100
)

# SHAP global

shap_importance <- tibble::tibble(
  feature = colnames(shap_train),
  mean_abs_shap = colMeans(abs(shap_train), na.rm = TRUE)
) %>%
  dplyr::arrange(dplyr::desc(mean_abs_shap))

print(head(shap_importance, 23))

ggplot(shap_importance,
       aes(x = reorder(feature, mean_abs_shap),
           y = mean_abs_shap)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(
    x = "Variable",
    y = "Valor medio absoluto de SHAP",
    title = "Importancia global de las variables según SHAP (entrenamiento)"
  ) +
  theme_minimal()

# SHAP local

i <- 1
shap_case <- tibble::tibble(
  feature    = colnames(shap_train),
  shap_value = as.numeric(shap_train[i, ])
) %>%
  dplyr::arrange(dplyr::desc(abs(shap_value)))

head(shap_case, 23)

ggplot(
  shap_case,
  aes(x = reorder(feature, shap_value),
      y = shap_value,
      fill = shap_value > 0)
) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(
    values = c("TRUE" = "firebrick", "FALSE" = "steelblue"),
    guide = "none"
  ) +
  labs(
    x = "Variable",
    y = "Valor SHAP",
    title = "Explicación local de una predicción individual mediante SHAP"
  ) +
  theme_minimal()

# Prueba Final del Modelo Óptimo

X_test <- test %>% select(-Grade)

X_test_num <- X_test
X_test_num[] <- lapply(X_test_num, function(x) {
  if (is.factor(x)) as.integer(x)
  else x
})

# SHAP en test

set.seed(123)
shap_test <- fastshap::explain(
  object = rf_native,
  X = X_test_num,
  pred_wrapper = pred_fun_final,
  nsim = 100
)
# SHAP global en test

shap_test_importance <- tibble::tibble(
  feature = colnames(shap_test),
  mean_abs_shap = colMeans(abs(shap_test), na.rm = TRUE)
) %>% arrange(desc(mean_abs_shap))

print(head(shap_test_importance, 15))

ggplot(shap_test_importance,
       aes(x = reorder(feature, mean_abs_shap),
           y = mean_abs_shap)) +
  geom_col(fill = "darkorange") +
  coord_flip() +
  labs(
    x = "Variable",
    y = "Valor medio absoluto de SHAP",
    title = "Importancia global de las variables según SHAP (conjunto de prueba)"
  ) +
  theme_minimal()

# Comparación train SHAP y test SHAP

comp_shap <- tibble(
  feature = shap_importance$feature,
  shap_train = shap_importance$mean_abs_shap
) %>%
  left_join(shap_test_importance, by = "feature") %>%
  rename(shap_test = mean_abs_shap)
print(comp_shap)

# Spearman de concordancia

comp_shap_clean <- comp_shap %>%
  filter(
    is.finite(shap_train),
    is.finite(shap_test)
  ) %>%
  group_by(feature) %>%
  summarise(
    shap_train = mean(shap_train, na.rm = TRUE),
    shap_test  = mean(shap_test, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  filter(
    sd(shap_train) > 0,
    sd(shap_test) > 0
  )

if (nrow(comp_shap_clean) >= 2) {
  spearman_shap <- cor.test(
    comp_shap_clean$shap_train,
    comp_shap_clean$shap_test,
    method = "spearman"
  )
  print(spearman_shap)
} else {
  message("No hay suficientes variables con variación para calcular la correlación.")
}

# Resultados test

df_test <- data.frame(matrix(ncol = 0, nrow = nrow(test_inicial)))
resultados_test <- tibble::tibble(
  Grade = test_inicial$Grade,
  .pred_class = pred_test_class$.pred_class,
  .pred_prob  = pred_test_prob$.pred_GBM
)
resultados_test

resultados_test$Grade <- factor(
  resultados_test$Grade,
  levels = c("LGG", "GBM")
)

# Métricas finales

levels(resultados_test$Grade)

acc_test  <- yardstick::accuracy(resultados_test, truth = Grade, estimate = .pred_class)
rec_test  <- yardstick::recall(resultados_test, truth = Grade, estimate = .pred_class, event_level = "second")
prec_test <- yardstick::precision(resultados_test, truth = Grade, estimate = .pred_class, event_level = "second")
f1_test   <- yardstick::f_meas(resultados_test, truth = Grade, estimate = .pred_class, event_level = "second")

auc_test  <- yardstick::roc_auc(resultados_test, truth = Grade, .pred_prob)

tabla_metricas_test <- tibble::tibble(
  Metric = c("Accuracy", "Recall", "Precision", "F1", "AUC"),
  Value  = c(
    acc_test$.estimate,
    rec_test$.estimate,
    prec_test$.estimate,
    f1_test$.estimate,
    auc_test$.estimate
  )
)

print(tabla_metricas_test)

# Matriz de confusión

conf_mat_test <- conf_mat(resultados_test, truth = Grade, estimate = .pred_class)
print(conf_mat_test)

# Gráfico

roc_obj <- roc(
  response = resultados_test$Grade,
  predictor = resultados_test$.pred_prob,
  levels = c("LGG", "GBM"),
  direction = "<"
)

plot(
  roc_obj,
  col = "blue",
  lwd = 2,
  main = "Curva ROC del modelo Random Forest (conjunto de prueba)"
)

abline(a = 0, b = 1, lty = 2, col = "gray")

text(
  x = 0.6, y = 0.2,
  labels = paste("AUC =", round(auc(roc_obj), 3))
)

# Se guarda el modelo

saveRDS(fit_rf_final, "modelo_rf_final.rds")
saveRDS(list(media = media_age, sd = sd_age), "escala_age.rds")