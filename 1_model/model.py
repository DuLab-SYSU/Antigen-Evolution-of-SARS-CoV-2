# %%
import os
import time
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

import shap
import joblib

from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split, cross_val_score, GridSearchCV
from sklearn.preprocessing import StandardScaler
from sklearn.neural_network import MLPClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix
from sklearn.metrics import accuracy_score,roc_auc_score,classification_report,f1_score,precision_score,recall_score
from sklearn.svm import SVC
from xgboost import XGBClassifier

import warnings
warnings.filterwarnings("default")
import matplotlib as mpl

mpl.rcParams['font.family'] = 'Arial'
# %%
y = pd.read_csv('../0_preperation/data_duplicate.csv')['y']
x = pd.read_csv('./features.csv')
X_train, X_test, y_train, y_test = train_test_split(x, y, test_size=0.2, random_state=0)
dirt = 'model/'
if not os.path.exists(dirt):
    os.makedirs(dirt)

scaler = StandardScaler()
scaler = scaler.fit(X_train)
X_train = pd.DataFrame(scaler.transform(X_train),columns=list(x))
X_test = pd.DataFrame(scaler.transform(X_test),columns=list(x))
joblib.dump(scaler,'./model/scaler.pkl')
# %%

param_grid_lg = {
    'C': [i/100 for i in list(range(10, 200, 10))],
    'solver': ['liblinear','newton-cg','sag'],
    'random_state':[0]
}

lg = LogisticRegression(random_state=0,max_iter=5000)
grid_search_lg = GridSearchCV(lg, param_grid_lg, cv=10, n_jobs=15)
grid_search_lg.fit(X_train, y_train)

best_lg = grid_search_lg.best_estimator_
cross_val_scores = cross_val_score(best_lg, X_train, y_train, cv=10)
lg_params = grid_search_lg.best_params_

print('---------------------------------------------------------------------')
print(f"Best Parameters: ")
print(grid_search_lg.best_params_)
print(f"Cross-Validation Scores: {cross_val_scores}")

# %%
# 定义参数网格
param_grid_svm = {
    'C': [i/100 for i in list(range(0, 1001, 10))],
    'kernel': ['linear', 'poly', 'rbf', 'sigmoid'],
    'random_state':[0]
}

svm = SVC(random_state=0,probability=True)
grid_search_svm = GridSearchCV(svm, param_grid_svm, cv=10, n_jobs=15)
grid_search_svm.fit(np.array(X_train), y_train)

best_svm = grid_search_svm.best_estimator_
cross_val_scores = cross_val_score(best_svm, X_train, y_train, cv=10)
svm_params = grid_search_svm.best_params_

print('---------------------------------------------------------------------')
print(f"Best Parameters: ")
print(grid_search_svm.best_params_)
print(f"Cross-Validation Scores: {cross_val_scores}")

# %%
param_grid_rf = {
    'n_estimators': list(range(50, 121, 10)),
    'max_depth': list(range(2, 7)),
    'min_samples_split': list(range(2, 12, 2)),
    'min_samples_leaf':[4,5,6,7,8,10],
    'criterion': ['gini', 'entropy', 'log_loss'],
    'random_state':[0]
}

for i in param_grid_rf:
    print(len(param_grid_rf[i]))

rf = RandomForestClassifier(random_state=0)
grid_search_rf = GridSearchCV(rf, param_grid_rf, cv=10, n_jobs=25)
grid_search_rf.fit(X_train, y_train)

best_rf = grid_search_rf.best_estimator_
cross_val_scores = cross_val_score(best_rf, X_train, y_train, cv=10)
rf_params = grid_search_rf.best_params_

print('---------------------------------------------------------------------')
print(f"Best Parameters: ")
print(grid_search_rf.best_params_)
print(f"Cross-Validation Scores: {cross_val_scores}")

# %%
param_grid_xgb = {
    'n_estimators': list(range(50, 120, 10)),
    'max_depth': list(range(2, 10,2)),
    'min_child_weight': [1, 3, 5, 7],
    'learning_rate': [0.001,0.01, 0.1, 0.3],
    'reg_lambda': [0, 0.01, 0.1,  0.5,  1],
    'random_state':[0]
}

xgb = XGBClassifier(random_state=0)
grid_search_xgb = GridSearchCV(xgb, param_grid_xgb, cv=10, n_jobs=20)
grid_search_xgb.fit(X_train, y_train)

best_xgb = grid_search_xgb.best_estimator_
cross_val_scores = cross_val_score(best_xgb, X_train, y_train, cv=10)
xgb_params = grid_search_xgb.best_params_

print('---------------------------------------------------------------------')
print(f"Best Parameters: ")
print(grid_search_xgb.best_params_)
print(f"Cross-Validation Scores: {cross_val_scores}")

# %%
param_grid_mlp = {
    'hidden_layer_sizes': [(20,), (30, 15),(15, ),(20,10)],
    'activation': ['logistic', 'tanh', 'relu'],
    'alpha': [0.001,0.005, 0.01],
    'max_iter':[3000],
    'random_state':[0],
}

mlp_clf = MLPClassifier(random_state=0)
grid_search_mlp = GridSearchCV(mlp_clf, param_grid_mlp, cv=10, n_jobs=-1, error_score='raise')
grid_search_mlp.fit(X_train, y_train)

best_mlp = grid_search_mlp.best_estimator_
mlp_paras = grid_search_mlp.best_params_
cross_val_scores_mlp = cross_val_score(best_mlp, X_train, y_train, cv=10)

print("Best MLP Model:")
print(f"Best Parameters\n: {grid_search_mlp.best_params_}")
print(f"Cross-Validation Scores: {cross_val_scores_mlp}")


# %%
random_forest = RandomForestClassifier(**rf_params)
xgboost = XGBClassifier(**xgb_params)
lg = LogisticRegression(**lg_params)
mlp = MLPClassifier(**mlp_paras)
svm = SVC(**svm_params)
# %%

models = [random_forest, xgboost,mlp,lg,svm]
model_names = ['Random Forest', 'XGBoost','MLP','LG','svm']
auc = []
acc = []
f1 = []
precision = []
recall = []
sensitivities = []
specificities = []

for model, model_name in zip(models, model_names):
    model.fit(X_train,y_train)
    print('------------------------------')
    print(model_name)
    

    
    auc.append(roc_auc_score(y_test, model.predict(X_test)))
    acc.append(accuracy_score(y_test, model.predict(X_test)))
    f1.append(f1_score(y_test, model.predict(X_test)))
    print(classification_report(y_test, model.predict(X_test)))
    print(roc_auc_score(y_test, model.predict(X_test)))
    joblib.dump(model,dirt+model_name+'.pkl')

# %%
result = {'AUC' : auc,
'Acc' : acc,
'F1-score' : f1,
'Precision' : precision,
'Recall' : recall,
'Sensitivity' : sensitivities,
'Specificity' : specificities,      
         }
result = pd.DataFrame(result)
result['Model'] = model_names
result.to_csv('./model_performance.csv',index=False)


# %%
feature_names = list(x)
feature_names

# %%
feature_names = ['epitope_A', 'epitope_B', 'epitope_C', 'epitope_D','epitope_E','epitope_F', 
                 'charge', 'polar', 'hydrophobic', 'accessible Surface', 'volumn', 
                 'receptor binding']
plt.figure(figsize=(6,3))
explainer = shap.Explainer(random_forest, X_train)  
shap_values = explainer.shap_values(X_train,check_additivity=False )  
X_test_with_names = pd.DataFrame(X_train, columns=feature_names)
shap.summary_plot(shap_values[:,:,1], X_train, feature_names=feature_names,show=False)
plt.show()

# %%
feature_names
shap_values_mean = np.mean(abs(shap_values[:,:,1]), axis=0) / sum(np.mean(abs(shap_values[:,:,1]), axis=0))  # 替换成你的SHAP值数组
contribution_frame = {
    'feature_names':feature_names,
    'shape_value':shap_values_mean
}
contribution_frame = pd.DataFrame(contribution_frame)
contribution_frame.to_csv('./feature_contribution.csv',index=False)
