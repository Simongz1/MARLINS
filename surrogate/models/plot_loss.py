import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

data = pd.read_csv('increment_surrogate_v3_loss.csv')
plt.semilogy(data['consistency_loss'], label='Validation Loss')
plt.xlabel('epoch')
plt.ylabel('loss')
plt.legend()
plt.savefig('loss_plot.png')
plt.show()