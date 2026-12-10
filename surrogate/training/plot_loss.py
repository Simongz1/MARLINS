import matplotlib.pyplot as plt
import json

def plot_loss(file_path):
    with open(file_path, 'r') as f:
        loss_data = json.load(f)
    plt.plot(loss_data['train'], label='Train Loss')
    plt.plot(loss_data['val'], label='Validation Loss')
    plt.xlabel('Epochs')
    plt.ylabel('Loss')
    plt.legend()
    plt.show()

