import pandas as pd
import math
import joblib
from tqdm import tqdm
import numpy as np

data = pd.read_csv('./data_features.csv')

list(data)

rf = joblib.load('../1_model/model/Random Forest.pkl')
scaler = joblib.load('../1_model/model/scaler.pkl')

feature_name = list(rf.feature_names_in_)
feature_name

x = pd.DataFrame(scaler.transform(data[feature_name]), columns=feature_name)
y = rf.predict_proba(x)
data['pred_y'] = y[:, 1]

y = rf.predict(x)
data['pred_y_label'] = y
y

from sklearn.metrics import roc_auc_score, accuracy_score, confusion_matrix

y_true = data['y']
y_pred = data['pred_y']

auc = roc_auc_score(y_true, y_pred)

acc = accuracy_score(y_true, y)

cm = confusion_matrix(y_true, y)

print(f"AUC: {auc:.4f}")
print(f"ACC: {acc:.4f}")
print("Confusion Matrix:")
print(cm)

c = {'true': y_true,
     'probe': y}

data.to_csv('result.csv', index=False)
