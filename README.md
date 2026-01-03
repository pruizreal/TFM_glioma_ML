# Clasificación de Gliomas (LGG vs GBM)

Este repositorio contiene un proyecto de *machine learning* cuyo objetivo es clasificar gliomas en **LGG** o **GBM** utilizando variables clínicas y mutaciones génicas del conjunto de datos a partir del TCGA y CGGA.

---

## Descripción general

El proyecto incluye:

- Preprocesamiento de datos  
- Análisis exploratorio de datos (EDA)  
- Construcción y evaluación de modelos  
- Selección y ajuste de hiperparámetros  
- Interpretabilidad mediante SHAP  
- Evaluación final sobre un conjunto test  

---

## Contenido del repositorio

├── codigo_pruizreal.R

├── TCGA_GBM_LGG_Mutations_all.csv

├── codigo_app_pruizreal.rds

├── modelo_rf_final.rds

├── escala_age.rds

└── README.md  

Descripción de los archivos:

- codigo_pruizreal.R : código completo del análisis y modelado

- TCGA_GBM_LGG_Mutations_all.csv : dataset original  

- codigo_app_pruizreal.rds : código de la aplicación Shiny generada

- modelo_rf_final.rds : modelo Random Forest entrenado seleccionado

- escala_age.rds :  media y desviación estándar usadas para normalizar la edad 

- README.md  

---

## Datos

Fuente: TCGA y CGGA (gliomas LGG y GBM)

Número inicial de observaciones: 862

Variables:
- Demográficas: edad, sexo, raza  
- Mutaciones génicas (variables binarias)  

Variable objetivo: **Grade (LGG / GBM)**

Los registros con valores "--" o "not reported" fueron eliminados antes del análisis.


## Uso

1. Colocar el archivo CSV en el directorio del proyecto  
2. Ejecutar el script incluido en `codigo_completo.pdf`  
3. Al finalizar se generan los archivos:

modelo_rf_final.rds  
escala_age.rds  

Para cargar el modelo en R:

modelo <- readRDS("modelo_rf_final.rds")  
escala <- readRDS("escala_age.rds")

---

## Requisitos

R ≥ 4.2  

Paquetes:

bonsai

car

caret

dplyr

fastshap

here

kknn

magrittr

nnet

randomForest

ranger

rsample

themis

tidymodels

xgboost

yardstick

---

## Nota

Este proyecto tiene fines académicos y de aprendizaje.  
No debe utilizarse con fines clínicos ni diagnósticos.

---

## Autora

Paula María Ruiz Real  
Máster universitario Online de Bioinformática y Bioestadística (interuniversitario: UOC, UB) 
2025